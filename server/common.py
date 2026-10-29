"""Paths, settings, project storage, background jobs and process handling shared by the whole app."""
from __future__ import annotations

import json
import os
import signal
import subprocess
import threading
import time
import traceback
import uuid
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HOME = Path(os.environ.get("PP_HOME", Path.home() / "Library" / "Application Support" / "PRIDEPackager"))
PROJECTS = HOME / "projects"
TOOLS = HOME / "tools"
for _d in (PROJECTS, TOOLS):
    _d.mkdir(parents=True, exist_ok=True)
VERSION = (ROOT / "VERSION").read_text().strip() if (ROOT / "VERSION").exists() else "dev"


class UserFacingError(Exception):
    """A problem the user can fix; the message is written for them and shown without a traceback."""


class Cancelled(Exception):
    """The user stopped a job."""


# ---------------------------------------------------------------- JSON on disk
def write_json(path: Path, obj) -> None:
    """Write a temporary file, then rename it over the old one, so a reader never sees half a file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    tmp.write_text(json.dumps(obj, indent=1, default=str))
    os.replace(tmp, path)


def read_json(path: Path, default=None):
    path = Path(path)
    for attempt in range(5):
        try:
            return json.loads(path.read_text())
        except FileNotFoundError:
            return default
        except json.JSONDecodeError:
            if attempt == 4:
                raise
            time.sleep(0.05)


# ---------------------------------------------------------------- settings (remembered between projects)
SETTINGS = HOME / "settings.json"


def load_settings() -> dict:
    return read_json(SETTINGS, {}) or {}


def save_settings(d: dict) -> dict:
    cur = load_settings()
    cur.update(d)
    write_json(SETTINGS, cur)
    return cur


# ---------------------------------------------------------------- projects
METADATA_FIELDS = [
    # key, label (UI); everything here ends up in submission.px
    "project_title", "project_description", "sample_processing_protocol", "data_processing_protocol", "keywords",
    "experiment_type", "species", "tissue", "cell_type", "disease", "instrument", "modification", "quantification",
    "pubmed_id", "doi", "reanalysis", "other_omics_link", "experimental_factor", "reason_for_partial",
    "submitter_name", "submitter_email", "submitter_affiliation", "submitter_pride_login",
    "lab_head_name", "lab_head_email", "lab_head_affiliation",
]
CV_FIELDS = {"experiment_type", "species", "tissue", "cell_type", "disease", "instrument", "modification", "quantification"}


def new_project(name: str) -> dict:
    pid = uuid.uuid4().hex[:10]
    now = time.time()
    p = {
        "id": pid, "name": name or "Untitled submission", "created": now, "updated": now, "version": VERSION,
        "acquisition": "",            # "DDA" | "DIA" | "" (unknown yet)
        "out_dir": "",                # where the package is built; empty = ask at Build
        "files": [],                  # see package.add_file
        "metadata": {k: ([] if k in CV_FIELDS else "") for k in METADATA_FIELDS},
        "samples": [],                # SDRF rows, one per raw file
        "choices": {"result_route": "", "link_mode": "link"},
        "build": {},                  # last build: folder, time, files, checksum state
    }
    # contact details are remembered between projects (they are the user's own)
    st = load_settings().get("contact", {})
    for k, v in st.items():
        if k in p["metadata"] and v:
            p["metadata"][k] = v
    save_project(p)
    return p


def project_dir(pid: str) -> Path:
    d = (PROJECTS / pid).resolve()
    if not str(d).startswith(str(PROJECTS.resolve())) or not pid.isalnum():
        raise UserFacingError("Unknown project.")
    return d


def load_project(pid: str) -> dict:
    p = read_json(project_dir(pid) / "project.json")
    if p is None:
        raise UserFacingError("That project no longer exists.")
    return p


_plock = threading.Lock()


def save_project(p: dict) -> dict:
    with _plock:
        p["updated"] = time.time()
        write_json(project_dir(p["id"]) / "project.json", p)
    return p


def list_projects() -> list[dict]:
    out = []
    for d in PROJECTS.iterdir():
        p = read_json(d / "project.json") if d.is_dir() else None
        if p:
            out.append({"id": p["id"], "name": p["name"], "updated": p["updated"], "files": len(p["files"]),
                        "built": bool(p.get("build", {}).get("folder"))})
    return sorted(out, key=lambda r: -r["updated"])


# ---------------------------------------------------------------- background jobs
class Job:
    """One long operation (convert, checksum, build) running in a thread, reporting progress the UI polls."""

    def __init__(self, kind: str, project: str, title: str):
        self.id = uuid.uuid4().hex[:10]
        self.kind, self.project, self.title = kind, project, title
        self.state, self.fraction, self.message, self.error, self.result = "running", 0.0, "Starting", None, None
        self.started, self.ended = time.time(), None
        self.log: list[str] = []
        self._cancel = threading.Event()

    def progress(self, fraction: float, message: str = "") -> None:
        self.check()
        self.fraction = max(0.0, min(1.0, float(fraction)))
        if message:
            self.message = message
            if not self.log or self.log[-1] != message:
                self.log.append(message)

    def cancelled(self) -> bool:
        return self._cancel.is_set()

    def check(self) -> None:
        if self._cancel.is_set():
            raise Cancelled()

    def cancel(self) -> None:
        self._cancel.set()

    def public(self) -> dict:
        return {"id": self.id, "kind": self.kind, "project": self.project, "title": self.title, "state": self.state,
                "fraction": self.fraction, "message": self.message, "error": self.error, "result": self.result,
                "started": self.started, "ended": self.ended, "log": self.log[-30:]}


JOBS: dict[str, Job] = {}
_job_lock = threading.Lock()
_one_heavy = threading.Semaphore(1)        # one heavy job at a time: they compete for the same disk


def start_job(kind: str, project: str, title: str, fn, *args, **kw) -> Job:
    job = Job(kind, project, title)
    with _job_lock:
        JOBS[job.id] = job

    def work():
        if not _one_heavy.acquire(blocking=False):
            job.message = "Waiting for the job before it to finish"
            _one_heavy.acquire()
        try:
            job.result = fn(job, *args, **kw)
            job.state, job.fraction, job.message = "done", 1.0, "Done"
        except Cancelled:
            job.state, job.message = "cancelled", "Stopped"
        except UserFacingError as e:
            job.state, job.error = "error", str(e)
        except Exception as e:  # noqa: BLE001
            print(traceback.format_exc(), flush=True)
            job.state, job.error = "error", f"{type(e).__name__}: {e}"
        finally:
            job.ended = time.time()
            _one_heavy.release()

    threading.Thread(target=work, daemon=True, name=f"job-{kind}").start()
    return job


def project_jobs(pid: str) -> list[dict]:
    return [j.public() for j in JOBS.values() if j.project == pid]


# ---------------------------------------------------------------- subprocesses
def run_proc(cmd: list[str], job: Job | None = None, cwd: str | None = None, on_line=None, env=None) -> tuple[int, str]:
    """Run a program, stream its output lines to on_line, stop it if the job is cancelled.

    Returns (exit code, last ~200 lines of output). The process is a child of the server, so quitting the app
    (lifecycle.stop_children) also stops it.
    """
    p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace",
                         env={**os.environ, **(env or {})}, start_new_session=True)
    tail: list[str] = []
    stop = threading.Event()

    def watch():
        while not stop.wait(0.5):
            if job is not None and job.cancelled() and p.poll() is None:
                try:
                    os.killpg(p.pid, signal.SIGTERM)
                except (ProcessLookupError, PermissionError):
                    pass
    threading.Thread(target=watch, daemon=True).start()
    try:
        for line in p.stdout:
            line = line.rstrip()
            tail = (tail + [line])[-200:]
            if on_line:
                on_line(line)
        p.wait()
    finally:
        stop.set()
    if job is not None and job.cancelled():
        raise Cancelled()
    return p.returncode, "\n".join(tail)
