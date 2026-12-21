#!/usr/bin/env python3

import argparse
import base64
import csv
import io
import json
import mimetypes
import os
import queue
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
import urllib.parse
import uuid
import zipfile
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
WEB_DIR = Path(__file__).resolve().parent
STATIC_DIR = WEB_DIR / "static"
OUT_ROOT = BASE_DIR / "out"
UPLOAD_CACHE = OUT_ROOT / ".web_uploads"

VALID_STAGES = {"all", "design", "predict", "model"}
FIGURE_SPECS = [
    ("Rerank_Designs", "Composite Re-ranking (Top-K)", ["Rerank_Designs.png", "Rerank_Designs.pdf"]),
    ("Structure_Terms", "Structural Feature Z-Scores", ["Structure_Terms.png", "Structure_Terms.pdf"]),
    ("WT_Hotspots", "WT Interface Hotspots", ["WT_Hotspots.png", "WT_Hotspots.pdf"]),
    ("Bubble_Heatmap", "Saturation Mutagenesis Heatmap", ["Bubble_Heatmap.png", "Bubble_Heatmap.pdf"]),
    ("Chord_Interaction", "WT Interaction Network", ["Chord_Interaction.png", "Chord_Interaction.pdf"]),
    ("Interaction_Analysis", "Non-covalent Interaction Counts", ["Interaction_Analysis.png", "Interaction_Analysis.pdf"]),
]


def parse_config_sh() -> dict:
    """Read default parameters from config.sh."""
    defaults = {
        "INTERFACE_RADIUS": "8.0",
        "BIND_PREDICTOR": "pythia",
        "STAB_PREDICTOR": "spurs",
        "ML_STAB_MAX": "0.5",
        "MODEL_TOP_K": "50",
        "TRIM_TOPK": "20",
        "GPU": "0",
        "TMOL_NSTRUCT": "100",
        "TMOL_BATCH": "100",
        "TMOL_PACK": "400",
        "THREAD": "16",
        "CONDA_BASE": "",
        "CONDA_ENV": "",
    }
    cfg = BASE_DIR / "config.sh"
    if not cfg.exists():
        return defaults
    pattern = re.compile(r'^([A-Z0-9_]+)=(?:"([^"]*)"|\'([^\']*)\'|([^\s#]+))')
    for line in cfg.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        m = pattern.match(line)
        if m:
            key = m.group(1)
            val = m.group(2) if m.group(2) is not None else (
                m.group(3) if m.group(3) is not None else m.group(4)
            )
            if key in defaults:
                defaults[key] = val
    return defaults


def resolve_python_bin(cfg: dict) -> str:
    """Prefer the configured conda python if available (for Biopython CIF support)."""
    cbase = cfg.get("CONDA_BASE", "")
    cenv = cfg.get("CONDA_ENV", "")
    if cbase and cenv:
        cand = Path(cbase) / "envs" / cenv / "bin" / "python"
        if cand.is_file():
            return str(cand)
    return sys.executable or "python3"


def safe_stem(name: str) -> str:
    stem = Path(name).stem
    stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", stem).strip("._")
    return stem or "complex"


def sanitize_chain_list(val: str) -> str:
    tokens = [t.strip().upper() for t in re.split(r"[,;\s]+", val or "") if t.strip()]
    for t in tokens:
        if not re.fullmatch(r"[A-Z0-9]", t):
            raise ValueError(f"Invalid chain identifier: {t}")
    return ",".join(dict.fromkeys(tokens))


class JobManager:
    """Single-GPU FIFO background runner for pipeline.sh + discovery of existing out/*_out jobs."""

    def __init__(self):
        self._lock = threading.Lock()
        self._queue: queue.Queue = queue.Queue()
        self._jobs: dict = {}
        self._procs: dict = {}
        self._active_job_id = None
        OUT_ROOT.mkdir(parents=True, exist_ok=True)
        UPLOAD_CACHE.mkdir(parents=True, exist_ok=True)
        self._discover_existing()
        self._worker = threading.Thread(target=self._worker_loop, daemon=True)
        self._worker.start()

    def _discover_existing(self):
        if not OUT_ROOT.exists():
            return
        for d in sorted(OUT_ROOT.iterdir(), key=lambda p: p.stat().st_mtime, reverse=True):
            if not d.is_dir() or d.name.startswith("."):
                continue
            meta_file = d / ".web_job.json"
            if meta_file.exists():
                try:
                    meta = json.loads(meta_file.read_text(encoding="utf-8"))
                    if meta.get("status") in ("queued", "running"):
                        meta["status"] = "interrupted"
                    self._jobs[meta["job_id"]] = meta
                    continue
                except Exception:
                    pass

            if (d / ".stages").is_dir() or (d / "result").is_dir():
                jid = d.name
                done_model = (d / ".stages" / "model.done").is_file() or (d / "result" / "fusion_scores.csv").is_file()
                done_pred = (d / ".stages" / "predict.done").is_file()
                done_des = (d / ".stages" / "design.done").is_file()
                status = "completed" if (done_model or done_pred or done_des) else "unknown"
                self._jobs[jid] = {
                    "job_id": jid,
                    "name": d.name[:-4] if d.name.endswith("_out") else d.name,
                    "out_dir": str(d),
                    "status": status,
                    "created_at": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(d.stat().st_mtime)),
                    "source": "cli",
                    "params": {},
                }

    def _save_meta(self, meta: dict):
        out_dir = Path(meta["out_dir"])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / ".web_job.json").write_text(
            json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8"
        )

    def submit(self, upload_id: str, params: dict) -> dict:
        up_dir = UPLOAD_CACHE / upload_id
        if not up_dir.is_dir():
            raise ValueError("Uploaded structure expired or not found; please re-upload.")
        meta_up = json.loads((up_dir / "meta.json").read_text(encoding="utf-8"))
        src_file = Path(meta_up["raw_path"])
        if not src_file.is_file():
            raise ValueError("Uploaded structure file missing.")

        rec = sanitize_chain_list(params.get("rec", ""))
        lig = sanitize_chain_list(params.get("lig", ""))
        if not rec or not lig:
            raise ValueError("Both receptor chain(s) and design chain are required.")
        if len(lig.split(",")) != 1:
            raise ValueError("Design (mutate) chain must be a single chain.")
        if set(rec.split(",")) & set(lig.split(",")):
            raise ValueError("Receptor and design chains must not overlap.")

        stage = str(params.get("stage", "all")).strip().lower()
        if stage not in VALID_STAGES:
            raise ValueError(f"Invalid stage: {stage}")

        stem = safe_stem(params.get("job_name") or meta_up["filename"])
        ts = time.strftime("%Y%m%d_%H%M%S")
        job_id = f"{stem}_{ts}_{uuid.uuid4().hex[:4]}"
        out_dir = OUT_ROOT / f"{job_id}_out"
        out_dir.mkdir(parents=True, exist_ok=True)
        job_input = out_dir / meta_up["filename"]
        shutil.copy2(src_file, job_input)

        cmd = [
            "bash",
            str(BASE_DIR / "pipeline.sh"),
            "-p", str(job_input),
            "-r", rec,
            "-l", lig,
            "-o", str(out_dir),
            "--stage", stage,
        ]
        for flag, key in [
            ("--top-k", "top_k"),
            ("--nstruct", "nstruct"),
            ("--batch", "batch"),
            ("--pack", "pack"),
            ("--device", "device"),
            ("-t", "thread"),
            ("--conda-base", "conda_base"),
        ]:
            v = str(params.get(key, "")).strip()
            if v != "":
                cmd += [flag, v]
        if params.get("force"):
            cmd.append("--force")

        meta = {
            "job_id": job_id,
            "name": stem,
            "filename": meta_up["filename"],
            "out_dir": str(out_dir),
            "log_file": str(out_dir / "web_run.log"),
            "status": "queued",
            "created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            "started_at": None,
            "finished_at": None,
            "returncode": None,
            "source": "web",
            "command": cmd,
            "params": {
                "rec": rec,
                "lig": lig,
                "stage": stage,
                "top_k": params.get("top_k", ""),
                "nstruct": params.get("nstruct", ""),
                "batch": params.get("batch", ""),
                "pack": params.get("pack", ""),
                "device": params.get("device", ""),
                "thread": params.get("thread", ""),
            },
        }
        with self._lock:
            self._jobs[job_id] = meta
            self._save_meta(meta)
        self._queue.put(job_id)
        return meta

    def _worker_loop(self):
        while True:
            job_id = self._queue.get()
            try:
                with self._lock:
                    meta = self._jobs.get(job_id)
                    if not meta or meta["status"] == "cancelled":
                        continue
                    meta["status"] = "running"
                    meta["started_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
                    self._active_job_id = job_id
                    self._save_meta(meta)
                    cmd = list(meta["command"])
                    log_path = Path(meta["log_file"])

                with open(log_path, "w", encoding="utf-8", errors="replace") as lf:
                    lf.write(f"[web] Command: {' '.join(cmd)}\n")
                    lf.flush()
                    popen_kwargs = {
                        "cwd": str(BASE_DIR),
                        "stdout": lf,
                        "stderr": subprocess.STDOUT,
                    }
                    if os.name != "nt":
                        popen_kwargs["preexec_fn"] = os.setsid
                    proc = subprocess.Popen(cmd, **popen_kwargs)
                    with self._lock:
                        self._procs[job_id] = proc
                    rc = proc.wait()

                with self._lock:
                    self._procs.pop(job_id, None)
                    self._active_job_id = None
                    meta = self._jobs[job_id]
                    meta["returncode"] = rc
                    meta["finished_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
                    if meta["status"] != "cancelled":
                        meta["status"] = "completed" if rc == 0 else "failed"
                    self._save_meta(meta)
            except Exception as exc:
                with self._lock:
                    self._active_job_id = None
                    if job_id in self._jobs:
                        self._jobs[job_id]["status"] = "failed"
                        self._jobs[job_id]["error"] = str(exc)
                        self._jobs[job_id]["finished_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
                        self._save_meta(self._jobs[job_id])
            finally:
                self._queue.task_done()

    def cancel(self, job_id: str) -> dict:
        with self._lock:
            meta = self._jobs.get(job_id)
            if not meta:
                raise KeyError("Job not found")
            if meta["status"] in ("queued", "running"):
                meta["status"] = "cancelled"
                meta["finished_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
                proc = self._procs.get(job_id)
                if proc and proc.poll() is None:
                    try:
                        if os.name != "nt":
                            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
                        else:
                            proc.terminate()
                    except Exception:
                        pass
                self._save_meta(meta)
            return meta

    def list_jobs(self) -> list:
        with self._lock:
            items = list(self._jobs.values())
        items.sort(key=lambda m: m.get("created_at", ""), reverse=True)
        return [
            {
                "job_id": m["job_id"],
                "name": m["name"],
                "status": m["status"],
                "created_at": m.get("created_at", ""),
                "source": m.get("source", "web"),
                "params": m.get("params", {}),
            }
            for m in items
        ]

    def get_detail(self, job_id: str) -> dict:
        with self._lock:
            meta = self._jobs.get(job_id)
            if not meta:
                raise KeyError("Job not found")
            detail = dict(meta)

        out_dir = Path(detail["out_dir"])
        stages = {
            s: (out_dir / ".stages" / f"{s}.done").is_file()
            for s in ("design", "predict", "model")
        }
        # Count modeling progress
        qfile = out_dir / "predict" / "model_queue.csv"
        mt_total = 0
        if qfile.is_file():
            try:
                mt_total = max(0, sum(1 for _ in open(qfile, encoding="utf-8", errors="replace")) - 1)
            except Exception:
                mt_total = 0
        wt_done = (out_dir / "tmol" / "wt" / "rep.pdb").is_file()
        mt_done = len(list((out_dir / "tmol" / "mt").glob("*/rep.pdb"))) if (out_dir / "tmol" / "mt").is_dir() else 0

        # Available tables
        tables = []
        for tname, rel in [
            ("fusion_scores.csv", "result/fusion_scores.csv"),
            ("interaction_summary.csv", "result/interaction_summary.csv"),
            ("model_queue.csv", "predict/model_queue.csv"),
            ("sites.csv", "design/sites.csv"),
        ]:
            if (out_dir / rel).is_file():
                tables.append({"name": tname, "relpath": rel})

        # Available figures
        figures = []
        res_dir = out_dir / "result"
        if res_dir.is_dir():
            for fid, title, candidates in FIGURE_SPECS:
                found = None
                pdf_alt = None
                for cand in candidates:
                    if (res_dir / cand).is_file():
                        if found is None:
                            found = f"result/{cand}"
                        if cand.endswith(".pdf"):
                            pdf_alt = f"result/{cand}"
                if found:
                    figures.append({
                        "id": fid,
                        "title": title,
                        "relpath": found,
                        "is_pdf": found.endswith(".pdf"),
                        "pdf_relpath": pdf_alt or found,
                    })

        # Log tail
        log_tail = ""
        log_file = Path(detail.get("log_file", "")) if detail.get("log_file") else None
        if log_file and log_file.is_file():
            try:
                lines = log_file.read_text(encoding="utf-8", errors="replace").splitlines()
                log_tail = "\n".join(lines[-120:])
            except Exception:
                pass

        run_summary = ""
        sum_file = out_dir / "result" / "run_summary.txt"
        if sum_file.is_file():
            run_summary = sum_file.read_text(encoding="utf-8", errors="replace")

        run_config = ""
        cfg_file = out_dir / "run_config.txt"
        if cfg_file.is_file():
            run_config = cfg_file.read_text(encoding="utf-8", errors="replace")

        detail["stages"] = stages
        detail["progress"] = {"wt_done": wt_done, "mt_done": mt_done, "mt_total": mt_total}
        detail["tables"] = tables
        detail["figures"] = figures
        detail["log_tail"] = log_tail
        detail["run_summary"] = run_summary
        detail["run_config"] = run_config
        return detail


MANAGER = None
CONFIG_DEFAULTS = {}


class TrimWebHandler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):
        sys.stderr.write(f"[web {time.strftime('%H:%M:%S')}] {fmt % args}\n")

    def _send_json(self, data, status=HTTPStatus.OK):
        raw = json.dumps(data, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.end_headers()
        self.wfile.write(raw)

    def _read_json(self, max_bytes=30 * 1024 * 1024) -> dict:
        length = int(self.headers.get("Content-Length", "0"))
        if length <= 0 or length > max_bytes:
            raise ValueError("Invalid or oversized request body (limit 30 MB).")
        return json.loads(self.rfile.read(length).decode("utf-8"))

    def do_GET(self):
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path
        qs = urllib.parse.parse_qs(parsed.query)

        try:
            if path in ("/", "/index.html"):
                html = (STATIC_DIR / "index.html").read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(html)))
                self.end_headers()
                self.wfile.write(html)
                return

            if path == "/api/config":
                self._send_json({
                    "defaults": CONFIG_DEFAULTS,
                    "base_dir": str(BASE_DIR),
                    "has_pipeline": (BASE_DIR / "pipeline.sh").is_file(),
                })
                return

            if path == "/api/jobs":
                self._send_json({"jobs": MANAGER.list_jobs()})
                return

            m_job = re.fullmatch(r"/api/jobs/([^/]+)", path)
            if m_job:
                jid = urllib.parse.unquote(m_job.group(1))
                self._send_json(MANAGER.get_detail(jid))
                return

            m_tbl = re.fullmatch(r"/api/jobs/([^/]+)/table", path)
            if m_tbl:
                jid = urllib.parse.unquote(m_tbl.group(1))
                detail = MANAGER.get_detail(jid)
                rel = (qs.get("relpath") or ["result/fusion_scores.csv"])[0]
                target = (Path(detail["out_dir"]) / rel).resolve()
                root = Path(detail["out_dir"]).resolve()
                if not str(target).startswith(str(root)) or not target.is_file():
                    self._send_json({"error": "Table file not found"}, HTTPStatus.NOT_FOUND)
                    return
                with open(target, newline="", encoding="utf-8", errors="replace") as fh:
                    reader = csv.DictReader(fh)
                    rows = list(reader)
                    cols = reader.fieldnames or []
                self._send_json({"columns": cols, "rows": rows[:500], "total_rows": len(rows)})
                return

            m_dl = re.fullmatch(r"/api/jobs/([^/]+)/download", path)
            if m_dl:
                jid = urllib.parse.unquote(m_dl.group(1))
                detail = MANAGER.get_detail(jid)
                out_dir = Path(detail["out_dir"])
                buf = io.BytesIO()
                with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
                    for sub in ("result", "design", "predict"):
                        sd = out_dir / sub
                        if sd.is_dir():
                            for f in sd.rglob("*"):
                                if f.is_file() and f.stat().st_size < 50 * 1024 * 1024:
                                    zf.write(f, f.relative_to(out_dir))
                    for topf in ("run_config.txt", "web_run.log"):
                        tf = out_dir / topf
                        if tf.is_file():
                            zf.write(tf, topf)
                raw = buf.getvalue()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "application/zip")
                self.send_header("Content-Disposition", f'attachment; filename="{detail["name"]}_TRIM_results.zip"')
                self.send_header("Content-Length", str(len(raw)))
                self.end_headers()
                self.wfile.write(raw)
                return

            m_file = re.fullmatch(r"/api/jobs/([^/]+)/file/(.+)", path)
            if m_file:
                jid = urllib.parse.unquote(m_file.group(1))
                rel = urllib.parse.unquote(m_file.group(2))
                detail = MANAGER.get_detail(jid)
                root = Path(detail["out_dir"]).resolve()
                target = (root / rel).resolve()
                if not str(target).startswith(str(root)) or not target.is_file():
                    self._send_json({"error": "File not found"}, HTTPStatus.NOT_FOUND)
                    return
                ctype, _ = mimetypes.guess_type(str(target))
                data = target.read_bytes()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", ctype or "application/octet-stream")
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

            self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)
        except KeyError as e:
            self._send_json({"error": str(e)}, HTTPStatus.NOT_FOUND)
        except Exception as e:
            self._send_json({"error": str(e)}, HTTPStatus.INTERNAL_SERVER_ERROR)

    def do_POST(self):
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path

        try:
            if path == "/api/inspect":
                body = self._read_json()
                filename = Path(body.get("filename", "complex.pdb")).name
                ext = Path(filename).suffix.lower()
                if ext not in (".pdb", ".cif", ".mmcif"):
                    raise ValueError("Only .pdb, .cif, or .mmcif structure files are supported.")
                raw_bytes = base64.b64decode(body.get("content_b64", ""))
                if not raw_bytes:
                    raise ValueError("Empty structure file.")

                upload_id = uuid.uuid4().hex[:12]
                up_dir = UPLOAD_CACHE / upload_id
                up_dir.mkdir(parents=True, exist_ok=True)
                raw_path = up_dir / filename
                raw_path.write_bytes(raw_bytes)

                py_bin = resolve_python_bin(CONFIG_DEFAULTS)
                sites_py = str(BASE_DIR / "tools" / "sites.py")
                pdb_for_chains = raw_path
                if ext in (".cif", ".mmcif"):
                    conv_pdb = up_dir / (safe_stem(filename) + ".pdb")
                    r_conv = subprocess.run(
                        [py_bin, sites_py, "--cif-to-pdb", str(raw_path), "--out", str(conv_pdb)],
                        capture_output=True, text=True, timeout=60,
                    )
                    if r_conv.returncode != 0:
                        raise ValueError(f"mmCIF conversion failed (Biopython required): {r_conv.stderr.strip()}")
                    pdb_for_chains = conv_pdb

                r_ch = subprocess.run(
                    [py_bin, sites_py, "--pdb", str(pdb_for_chains), "--list-chains"],
                    capture_output=True, text=True, timeout=30,
                )
                if r_ch.returncode != 0:
                    raise ValueError(f"Failed to parse chains: {r_ch.stderr.strip()}")

                chains = []
                for line in r_ch.stdout.strip().splitlines():
                    parts = line.split("\t")
                    if len(parts) >= 4:
                        chains.append({
                            "id": parts[0],
                            "n_res": int(parts[1]),
                            "start": int(parts[2]),
                            "end": int(parts[3]),
                        })
                if len(chains) < 2:
                    raise ValueError("Structure must contain at least 2 protein chains for PPI design.")

                (up_dir / "meta.json").write_text(
                    json.dumps({"upload_id": upload_id, "filename": filename, "raw_path": str(raw_path)}),
                    encoding="utf-8",
                )
                self._send_json({"upload_id": upload_id, "filename": filename, "chains": chains})
                return

            if path == "/api/jobs":
                body = self._read_json()
                meta = MANAGER.submit(body.get("upload_id", ""), body)
                self._send_json(meta, HTTPStatus.CREATED)
                return

            m_cancel = re.fullmatch(r"/api/jobs/([^/]+)/cancel", path)
            if m_cancel:
                jid = urllib.parse.unquote(m_cancel.group(1))
                meta = MANAGER.cancel(jid)
                self._send_json(meta)
                return

            self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)
        except ValueError as e:
            self._send_json({"error": str(e)}, HTTPStatus.BAD_REQUEST)
        except KeyError as e:
            self._send_json({"error": str(e)}, HTTPStatus.NOT_FOUND)
        except Exception as e:
            self._send_json({"error": str(e)}, HTTPStatus.INTERNAL_SERVER_ERROR)


def main():
    global MANAGER, CONFIG_DEFAULTS
    ap = argparse.ArgumentParser(description="TRIM Local Web Interface")
    ap.add_argument("--host", default="127.0.0.1", help="Bind address (default: 127.0.0.1)")
    ap.add_argument("--port", type=int, default=8501, help="Port (default: 8501)")
    args = ap.parse_args()

    CONFIG_DEFAULTS = parse_config_sh()
    MANAGER = JobManager()

    server = ThreadingHTTPServer((args.host, args.port), TrimWebHandler)
    print(f"TRIM Local Web UI running at: http://{args.host}:{args.port}", flush=True)
    if args.host == "127.0.0.1":
        print(f"If running on a remote GPU server, forward the port via:", flush=True)
        print(f"  ssh -L {args.port}:127.0.0.1:{args.port} <user>@<server>", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down TRIM Local Web UI...", flush=True)
        server.server_close()


if __name__ == "__main__":
    main()
