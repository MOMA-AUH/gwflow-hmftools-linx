"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import csv
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from zipfile import ZipFile
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
TASK = "linx__example"
GERMLINE = "linx_germline__example"
PLOTS = "linx_visualize__example"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status(name=TASK):
    row, = json.loads(gwflow("status", name, "--json").stdout)["tasks"]
    return row


def check_fit(directory):
    def read(suffix):
        with (directory / f"T.linx.{suffix}.tsv").open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    calls = read("svs")
    deletion, = (r for r in calls if r["type"] == "DEL")
    assert deletion["coordsStart"] == "chr21:33599000:1"
    assert deletion["coordsEnd"] == "chr21:33599251:-1"
    assert deletion["clusterId"] in {row["clusterId"] for row in read("clusters")}
    assert any(row["gene"] == "TEST21" for row in read("breakend"))
    fusion, = read("fusion")
    assert (fusion["name"], fusion["reportedType"], fusion["phased"]) == (
        "TEST21_TEST22", "KNOWN_PAIR", "INFRAME"
    ), fusion
    for suffix in ("drivers", "links", "driver.catalog"):
        read(suffix)
    return len(calls)


def check_germline(directory):
    def read(suffix):
        with (directory / f"T.linx.germline.{suffix}.tsv").open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    deletion, = read("disruption")
    assert (deletion["type"], deletion["positionStart"], deletion["positionEnd"]) == (
        "DEL", "33599000", "33599251"
    )
    assert any(row["gene"] == "TEST21" for row in read("breakend"))
    assert any(row["svId"] == deletion["svId"] for row in read("svs"))
    for name in ("clusters", "links", "driver.catalog"):
        read(name)


def exercise(work):
    results = work / "results" / TASK

    def run():
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    gwflow("run", GERMLINE)
    gwflow("wait", GERMLINE, "--interval", "1", "--timeout", "600")
    germline = status(GERMLINE)
    assert germline["next_action"] == "reuse" and germline["attempt_id"]
    gwflow("clean", GERMLINE, "--delete")
    check_germline(work / "results" / GERMLINE)
    assert status(GERMLINE)["next_action"] == "reuse"
    first = run()
    variants = check_fit(results)
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert check_fit(results) == variants
    assert run() == first
    gwflow("run", PLOTS)
    gwflow("wait", PLOTS, "--interval", "1", "--timeout", "600")
    assert status()["attempt_id"] == first
    gwflow("clean", PLOTS, "--delete")
    assert status(PLOTS)["next_action"] == "reuse"
    with ZipFile(work / "results" / PLOTS / "T.linx.reportable.zip") as archive:
        assert archive.testzip() is None
        name, = archive.namelist()
        assert name.startswith("T.cluster-") and name.endswith(".png")
        with archive.open(name) as stream:
            assert stream.read(8) == b"\x89PNG\r\n\x1a\n"
    profile = work / "profile.toml"
    profile.write_text(profile.read_text().replace("cores = 2", "cores = 1"))
    assert status()["next_action"] == "run"
    second = run()
    assert first != second
    assert check_fit(results) == variants
    return {"initial_attempt": first, "changed_attempt": second, "variants": variants,
            "germline_attempt": germline["attempt_id"], "plot": name}


def setup(work, image):
    for name in ("workflow.py", "profile.toml"):
        shutil.copy(ROOT / "example" / name, work)
    shutil.copytree(ROOT / "example/fixture", work / "fixture")
    package = files("gwflow_hmftools_linx")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-hmftools-linx"),
        "sif_sha256": sha,
        "image_registry_ref": manifest.get("runtime", {}).get("registry_ref"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, type=Path, help="Path to the cluster's Apptainer runtime SIF")
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    image = args.image.resolve(strict=True)
    if not image.is_file():
        parser.error("--image must name a local SIF file")
    if not os.access(GWFLOW, os.X_OK) or not shutil.which("apptainer"):
        parser.error("Install gwflow in the active Python environment and put apptainer on PATH")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work, image)
    if evidence["image_registry_ref"]:
        os.environ.pop("LINX_SIF", None)
        cache = work / "image-cache"
        os.environ["GWFLOW_IMAGE_CACHE"] = str(cache)
    else:
        os.environ["LINX_SIF"] = str(image)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "2", "--max-memory", "4g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work))
            if evidence["image_registry_ref"]:
                cached, = cache.glob("*.sif")
                with cached.open("rb") as stream:
                    evidence["cached_sif_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
                assert evidence["cached_sif_sha256"] == evidence["sif_sha256"], cached
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
