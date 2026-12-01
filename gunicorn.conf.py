"""Gunicorn settings for the API container, configured through the environment."""

import os

bind = "0.0.0.0:8000"
worker_class = "uvicorn_worker.UvicornWorker"
workers = int(os.environ.get("PLANNOTATE_WORKERS", 2))
# seconds without a heartbeat before a worker is killed and replaced
timeout = int(os.environ.get("PLANNOTATE_TIMEOUT", 300))
# stop a stuck BLAST/DIAMOND/Infernal run before the worker is killed, so the request
# fails with an error rather than a dropped connection. Workers inherit it.
# NOTE: this bounds each tool run, not the request. If several runs together exceed
# `timeout`, gunicorn kills the worker and the tool it was running is left behind,
# using CPU until it finishes or reaches this timeout.
os.environ.setdefault("PLANNOTATE_TOOL_TIMEOUT", str(max(timeout - 30, 1)))
