"""PRIDE Packager web server.  Run:  uvicorn server.app:app --port 8782"""
from __future__ import annotations

import os
import re
import subprocess
import threading
import uuid
from pathlib import Path
from urllib.parse import urlsplit

from fastapi import FastAPI, File, HTTPException, Request, Response, UploadFile
from fastapi.responses import JSONResponse, StreamingResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from . import common, detect, lifecycle, package
from .common import HOME, JOBS, ROOT, VERSION, UserFacingError, load_project, save_project

app = FastAPI(title="PRIDE Packager", version=VERSION)


@app.middleware("http")
async def same_origin_only(request: Request, call_next):
    """Refuse state-changing requests sent by other web sites. A page open on any site can POST to localhost
    without a preflight (a form, sendBeacon, text/plain fetch), so without this it could quit the app or start work.
    Requests from this app's own pages carry its own Origin; tools without a browser (curl, the launcher) send none."""
    if request.method not in ("GET", "HEAD", "OPTIONS"):
        origin = request.headers.get("origin")
        site = request.headers.get("sec-fetch-site")
        if site == "cross-site" or (origin is not None and urlsplit(origin).netloc != request.headers.get("host", "")):
            return JSONResponse({"detail": "Requests from other web sites are not accepted."}, status_code=403)
    return await call_next(request)
UPLOADS = HOME / "uploads"
print(f"PRIDE Packager {VERSION} — data in {HOME}", flush=True)
def _preload():
    try:
        from . import vocab
        vocab.preload()
    except Exception:  # noqa: BLE001 - lists load on first use instead
        pass


threading.Thread(target=_preload, daemon=True).start()
if lifecycle.start():
    print("Quits by itself when its last browser tab is closed (PP_KEEP_ALIVE=1 keeps it running).", flush=True)


@app.exception_handler(UserFacingError)
async def _user_error(request, exc):
    return JSONResponse({"detail": str(exc)}, status_code=400)


def _project(pid: str) -> dict:
    try:
        return load_project(pid)
    except UserFacingError as e:
        raise HTTPException(404, str(e))


def _view(p: dict) -> dict:
    """The project plus everything the UI needs to draw it (plan, checklist, running jobs)."""
    package.assign_targets(p)
    return {**p, "plan": package.plan(p), "jobs": common.project_jobs(p["id"]), "default_out": _default_out(p),
            "type_labels": detect.TYPE_LABEL}


def _default_out(p: dict) -> str:
    """On the Desktop, or at the top of the external drive the raw files are on: same disk = hard links, no extra space.
    Never inside the user's data folders."""
    if p.get("out_dir"):
        return p["out_dir"]
    name = "PRIDE_" + detect.clean_name(p["name"] or "submission")
    raws = [f for f in p["files"] if f["type"] == "RAW" and f.get("include")]
    if raws:
        parts = Path(raws[0]["path"]).parts
        if len(parts) > 2 and parts[1] == "Volumes":
            return str(Path("/", "Volumes", parts[2], name))
    return str(Path.home() / "Desktop" / name)


# ---------------------------------------------------------------- health, settings, lifecycle
@app.get("/api/health")
def health():
    return {"app": "pride-packager", "version": VERSION, "home": str(HOME)}


@app.post("/api/quit")
def quit_app():
    threading.Timer(0.4, lambda: lifecycle.quit_now("Quit was chosen in the app")).start()
    return {"ok": True}


@app.post("/api/alive")
async def page_alive(request: Request):
    lifecycle.alive((await request.body()).decode(errors="replace")[:64] or "page")
    return {"ok": True}


@app.post("/api/closing")
async def page_closing(request: Request):
    lifecycle.closing((await request.body()).decode(errors="replace")[:64] or "page")
    return Response(status_code=204)


@app.get("/api/window")
async def page_window(request: Request, page: str = "page"):
    import asyncio
    page = page[:64]

    async def stream():
        lifecycle.window_open(page)
        try:
            yield "retry: 1000\n\n"
            while not await request.is_disconnected():
                yield ": still here\n\n"
                await asyncio.sleep(2)
        finally:
            lifecycle.window_closed(page)
    return StreamingResponse(stream(), media_type="text/event-stream", headers={"Cache-Control": "no-cache"})


# ---------------------------------------------------------------- projects
class NewProject(BaseModel):
    name: str = ""


@app.get("/api/projects")
def projects():
    return common.list_projects()


@app.post("/api/projects")
def create_project(body: NewProject):
    return _view(common.new_project(body.name.strip()))


@app.get("/api/projects/{pid}")
def get_project(pid: str):
    return _view(_project(pid))


class Patch(BaseModel):
    name: str | None = None
    acquisition: str | None = None
    out_dir: str | None = None
    metadata: dict | None = None
    samples: list | None = None
    choices: dict | None = None
    factor: str | None = None


CONTACT_KEYS = ["submitter_name", "submitter_email", "submitter_affiliation", "submitter_pride_login",
                "lab_head_name", "lab_head_email", "lab_head_affiliation"]


@app.patch("/api/projects/{pid}")
def patch_project(pid: str, body: Patch):
    p = _project(pid)
    for k in ("name", "acquisition", "out_dir", "samples", "factor"):
        v = getattr(body, k)
        if v is not None:
            p[k] = v
    if body.choices:
        p.setdefault("choices", {}).update(body.choices)
    if body.metadata:
        for k, v in body.metadata.items():
            if k in common.METADATA_FIELDS:
                p["metadata"][k] = v
        # the contact block is the user's own and is offered again in the next project
        contact = {k: p["metadata"].get(k, "") for k in CONTACT_KEYS}
        common.save_settings({"contact": contact})
    save_project(p)
    return _view(p)


@app.delete("/api/projects/{pid}")
def delete_project(pid: str):
    """Forget a project (its list of files and answers). Never touches the data or a built package."""
    d = common.project_dir(pid)
    import shutil
    shutil.rmtree(d, ignore_errors=True)
    return {"ok": True}


# ---------------------------------------------------------------- files
class Paths(BaseModel):
    paths: list[str]


@app.post("/api/projects/{pid}/files")
def add_files(pid: str, body: Paths):
    p = _project(pid)
    res = package.add_files(p, body.paths)
    return {**_view(p), "added": res}


class FilePatch(BaseModel):
    type: str | None = None
    include: bool | None = None
    target_user: str | None = None


@app.patch("/api/projects/{pid}/files/{fid}")
def patch_file(pid: str, fid: str, body: FilePatch):
    p = _project(pid)
    f = package.file_by_id(p, fid)
    if body.type is not None:
        if body.type not in detect.TYPES:
            raise HTTPException(400, "Unknown file type")
        if body.type != f["type"]:
            f.setdefault("detected", {"type": f["type"], "role": f["role"]})
            f["role"] = (f["detected"]["role"] if body.type == f["detected"]["type"]
                         else f"{detect.TYPE_LABEL[body.type]} (type chosen by you)")
        f["type"] = body.type
    if body.include is not None:
        f["include"] = body.include
    if body.target_user is not None:
        t = body.target_user.strip()
        if t and detect.clean_name(t) != t:
            raise HTTPException(400, "Use only letters, digits, dot, underscore and hyphen (no spaces).")
        f["target_user"] = t
    package.assign_targets(p)
    save_project(p)
    return _view(p)


@app.delete("/api/projects/{pid}/files/{fid}")
def remove_file(pid: str, fid: str):
    p = _project(pid)
    p["files"] = [f for f in p["files"] if f["id"] != fid]
    save_project(p)
    return _view(p)


@app.post("/api/upload")
async def upload(files: list[UploadFile] = File(...)):
    """Small files dropped on the page (FASTA, sample sheet, reports). Raw files are chosen in place instead."""
    d = UPLOADS / uuid.uuid4().hex[:8]
    d.mkdir(parents=True)
    out = []
    for f in files:
        name = Path(f.filename).name or "file"
        dest = d / name
        with open(dest, "wb") as fh:
            while chunk := await f.read(1 << 20):
                fh.write(chunk)
        out.append(str(dest))
    return {"paths": out}


@app.get("/api/browse")
def browse(path: str = ""):
    p = Path(path).expanduser() if path else Path.home()
    if not p.exists() or not p.is_dir():
        raise HTTPException(404, f"No such folder: {p}")
    items = []
    try:
        entries = sorted(p.iterdir(), key=lambda x: x.name.lower())
    except PermissionError:
        raise HTTPException(403, f"macOS does not let the app read {p}. Allow it in System Settings → Privacy & Security → Files and Folders.")
    for e in entries:
        if e.name.startswith("."):
            continue
        try:
            c = detect.classify(e)
            vendor_dir = e.is_dir() and c["type"] == "RAW"
            items.append({"name": e.name, "path": str(e), "dir": e.is_dir() and not vendor_dir, "type": c["type"],
                          "role": c["role"], "size": (e.stat().st_size if e.is_file() else None)})
        except OSError:
            continue
    roots = [{"name": n, "path": str(Path.home() / n)} for n in ("Desktop", "Documents", "Downloads") if (Path.home() / n).exists()]
    roots.insert(0, {"name": "Home", "path": str(Path.home())})
    if Path("/Volumes").exists():
        roots += [{"name": v.name, "path": str(v)} for v in Path("/Volumes").iterdir() if not v.name.startswith(".")]
    return {"path": str(p), "parent": str(p.parent) if p.parent != p else None, "items": items, "roots": roots}


@app.post("/api/reveal")
def reveal(body: Paths):
    """Show a file or the built package in Finder."""
    for s in body.paths[:1]:
        if Path(s).exists():
            subprocess.run(["open", "-R", s], check=False)
    return {"ok": True}


# ---------------------------------------------------------------- vocabularies
@app.get("/api/vocab/{kind}")
def vocab_search(kind: str, q: str = "", online: bool = False, limit: int = 20):
    from . import vocab
    return vocab.search(kind, q, limit=limit, online=online)


@app.get("/api/projects/{pid}/suggest")
def suggest(pid: str):
    """Terms the app can propose from what it read (instrument, acquisition, modifications); the user confirms."""
    from . import vocab
    p = _project(pid)
    out = {"instrument": [], "experiment_type": [], "modification": [], "quantification": []}
    models = sorted({(f.get("info") or {}).get("instrument_model") for f in package.included(p, "RAW")} - {None, ""})
    for m in models:
        t = vocab.instrument_from_model(m)
        if t:
            out["instrument"].append(t)
    acq = package.plan(p)["acquisition"]
    if acq:
        out["experiment_type"] = vocab.experiment_type_for(acq)
    mods = set()
    for f in package.included(p):
        for m in (f.get("info") or {}).get("modifications", []):
            mods.add((str(m.get("unimod")), m.get("site"), m.get("fixed")))
    for uid, site, fixed in sorted(mods, key=str):
        t = vocab.modification_from_unimod(uid, site=site, fixed=fixed)
        if t:
            out["modification"].append(t)
    engines = package.plan(p)["engines"]
    if engines:
        out["quantification"] = vocab.quantification_for(engines[0], None)
    return out


@app.get("/api/projects/{pid}/draft")
def draft_text(pid: str):
    from . import draft
    return {"data_processing_protocol": draft.data_processing(_project(pid))}


# ---------------------------------------------------------------- previews
@app.get("/api/projects/{pid}/preview/px")
def preview_px(pid: str):
    p = _project(pid)
    package.assign_targets(p)
    out = Path(p.get("out_dir") or _default_out(p))
    paths = {f["id"]: str(out / package.FOLDER[f["type"]] / f["target"]) for f in package.included(p)}
    return {"text": "\n".join(package.px_lines(p, paths)), "folder": str(out)}


@app.get("/api/projects/{pid}/preview/sdrf")
def preview_sdrf(pid: str):
    return {"rows": package.sdrf_rows(_project(pid))}


# ---------------------------------------------------------------- actions (background jobs)
class Action(BaseModel):
    files: list[str] | None = None
    options: dict = {}


@app.post("/api/projects/{pid}/actions/{action}")
def run_action(pid: str, action: str, body: Action):
    from . import actions
    p = _project(pid)
    fn = actions.ACTIONS.get(action)
    if fn is None:
        raise HTTPException(404, "Unknown action")
    if any(j["state"] == "running" for j in common.project_jobs(pid)):
        raise HTTPException(409, "Another step is still running for this submission. Wait for it to finish or stop it.")
    title = actions.TITLES[action]
    job = common.start_job(action, pid, title, fn, pid, body.files, body.options)
    return job.public()


@app.get("/api/jobs/{jid}")
def job_status(jid: str):
    j = JOBS.get(jid)
    if not j:
        raise HTTPException(404, "Unknown job")
    return j.public()


@app.post("/api/jobs/{jid}/cancel")
def job_cancel(jid: str):
    j = JOBS.get(jid)
    if j:
        j.cancel()
    return {"ok": True}


app.mount("/", StaticFiles(directory=ROOT / "web", html=True), name="web")
