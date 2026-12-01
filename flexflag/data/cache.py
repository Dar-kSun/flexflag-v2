"""Download-once file cache. Every network fetch in flexflag goes through here."""

import time
from pathlib import Path

import requests

from flexflag.config import CACHE_DIR, HTTP_TIMEOUT_S


class NotFound(Exception):
    """The remote resource does not exist (HTTP 404)."""


# Statuses worth waiting out rather than failing on: the server is busy or is asking
# us to slow down. 429 matters for a batch run, which asks for many files at once.
RETRY_STATUS = (429, 500, 502, 503, 504)
MAX_BACKOFF_S = 30.0


def _backoff(resp, attempt: int) -> float:
    """How long to wait, preferring the server's own Retry-After header."""
    after = resp.headers.get("Retry-After", "") if resp is not None else ""
    try:
        return min(float(after), MAX_BACKOFF_S)
    except ValueError:
        return min(2.0**attempt, MAX_BACKOFF_S)


def fetch(url: str, subdir: str, name: str, retries: int = 5) -> Path:
    """Return a local path for `url`, downloading it on first use."""
    path = CACHE_DIR / subdir / name
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=HTTP_TIMEOUT_S)
        except requests.RequestException:
            if attempt == retries - 1:
                raise
            time.sleep(_backoff(None, attempt))
            continue
        if resp.status_code == 404:
            raise NotFound(url)
        if resp.status_code in RETRY_STATUS and attempt < retries - 1:
            time.sleep(_backoff(resp, attempt))
            continue
        resp.raise_for_status()
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(resp.content)
        tmp.replace(path)
        return path
    raise RuntimeError(f"unreachable: {url}")
