"""Build a deterministic, auditable native spectral source kit from tracked Git blobs."""
from __future__ import annotations

import hashlib
import io
import json
import pathlib
import subprocess
import sys
import tarfile
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
PREFIXES = ("src/", "include/", "tests/", "scripts/", "bindings/python/")
TOP = {"README.md", "LICENSE", "ARCHITECTURE.md", "Makefile", "CMakeLists.txt"}
REQUIRED = {"src/driver/umbra_main.f90", "src/core/umbra_polynomials.f90",
            "src/core/umbra_quadrature.f90", "src/dg/umbra_dg_basis.f90",
            "scripts/test_spectral_cli.py", "Makefile", "LICENSE"}


def git(*args: str) -> bytes:
    return subprocess.check_output(["git", *args], cwd=ROOT)


def collect() -> dict[str, tuple[int, bytes]]:
    files: dict[str, tuple[int, bytes]] = {}
    for entry in git("ls-tree", "-r", "-z", "HEAD").split(b"\0"):
        if not entry:
            continue
        meta, name = entry.split(b"\t", 1)
        mode, kind, oid = meta.decode("ascii").split()
        path = name.decode("utf-8")
        if path not in TOP and not path.startswith(PREFIXES):
            continue
        assert kind == "blob" and mode in ("100644", "100755"), path
        files[path] = (int(mode, 8) & 0o777, git("cat-file", "blob", oid))
    assert REQUIRED <= files.keys() and TOP <= files.keys()
    return files


def archive(files: dict[str, tuple[int, bytes]]) -> bytes:
    buf = io.BytesIO()
    manifest = {
        "version": "umbra-spectral-source-v1",
        "entries": [{"path": path, "mode": f"{mode:04o}", "sha256": hashlib.sha256(data).hexdigest()}
                    for path, (mode, data) in sorted(files.items())],
    }
    entries = dict(files)
    entries["SPECTRAL-SOURCE-MANIFEST.json"] = (
        0o644, (json.dumps(manifest, sort_keys=True, indent=2)+"\n").encode()
    )
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.USTAR_FORMAT) as tar:
        for path, (mode, data) in sorted(entries.items()):
            info = tarfile.TarInfo(path)
            info.mode = mode
            info.mtime = 0
            info.uid = info.gid = 0
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return buf.getvalue()


def verify_and_build(data: bytes, files: dict[str, tuple[int, bytes]]) -> None:
    with tempfile.TemporaryDirectory(prefix="umbra-spectral-") as tmp:
        work = pathlib.Path(tmp)
        source = work / "source"
        source.mkdir()
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:") as tar:
            assert set(tar.getnames()) == set(files) | {"SPECTRAL-SOURCE-MANIFEST.json"}
            for path, (mode, expected) in files.items():
                entry = tar.getmember(path)
                stream = tar.extractfile(entry)
                assert entry.isfile() and entry.mode == mode and stream is not None
                assert stream.read() == expected, path
            tar.extractall(source, filter="data")
        manifest = json.loads((source/"SPECTRAL-SOURCE-MANIFEST.json").read_text())
        for entry in manifest["entries"]:
            assert hashlib.sha256((source/entry["path"]).read_bytes()).hexdigest() == entry["sha256"]
        assert len(manifest["entries"]) == len(files)
        subprocess.run(["make", "all"], cwd=source, check=True)
        subprocess.run([sys.executable, str(source/"scripts/test_spectral_cli.py"), str(source/"bin/umbra")],
                       cwd=work, check=True)


def main() -> None:
    out = pathlib.Path(sys.argv[1]).resolve()
    files = collect()
    payload = archive(files)
    assert payload == archive(collect())
    verify_and_build(payload, files)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(payload)
    print(f"Exact detached spectral source: {len(files)} Git blobs, {len(payload)} bytes; "
          f"SHA256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
