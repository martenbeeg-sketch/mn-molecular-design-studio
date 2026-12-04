"""Install and launch the Studio scheduler services on a workstation."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile


WORKER_MODULE = "mn_molecular_design_studio.engine.workflow_engine.core.central_scheduler_worker"
SCHEDULER_SERVICE = "mn-compute-scheduler.service"
WORKER_SERVICES = ("studio-scheduler-worker@jobs.service", "studio-scheduler-worker@controllers.service")
STUDIO_PREFIXES = ("MN_MOLECULAR_DESIGN_STUDIO_", "MN_COMPUTE_SCHEDULER_", "MDS_", "DOCKER_")
WORKER_ENVIRONMENT = {"PATH", "PYTHONPATH", "PYTHONDONTWRITEBYTECODE", "TMPDIR"}

SCHEDULER_UNIT = """\
[Unit]
Description=MN Compute Scheduler API

[Service]
Type=exec
ExecStart="{python}" -m mn_compute_scheduler.cli serve --host 127.0.0.1 --port 8765
Restart=always
RestartSec=5s

[Install]
WantedBy=default.target
"""

WORKER_UNIT = """\
[Unit]
Description=Molecular Design Studio scheduler worker (%i)
Wants=mn-compute-scheduler.service studio-api.service
After=mn-compute-scheduler.service studio-api.service docker.service

[Service]
Type=exec
ExecStart=/usr/bin/python3 %h/.config/systemd/user/studio-scheduler-worker.py %i
Restart=always
RestartSec=5s

[Install]
WantedBy=default.target
"""


def unit_property(unit, name):
    return subprocess.check_output(
        ["systemctl", "--user", "show", unit, "--property", name, "--value"],
        text=True, timeout=5,
    ).strip()


def studio_api_process():
    pid = int(unit_property("studio-api.service", "MainPID"))
    if pid <= 0:
        raise RuntimeError("Waiting for Studio API to start.")
    process = Path("/proc") / str(pid)
    python = (process / "exe").resolve(strict=True)
    if not python.name.startswith("python"):
        raise RuntimeError("Waiting for Studio API Python to start.")
    return process, python


def start_worker(role):
    process, python = studio_api_process()
    source = (process / "cwd").resolve(strict=True)
    if not source.joinpath(*WORKER_MODULE.split(".")).with_suffix(".py").is_file():
        raise RuntimeError(f"Studio scheduler worker is unavailable in {source}.")

    environment = os.environ.copy()
    for entry in (process / "environ").read_bytes().split(b"\0"):
        if b"=" in entry:
            name, value = os.fsdecode(entry).split("=", 1)
            if name in WORKER_ENVIRONMENT or name.startswith(STUDIO_PREFIXES):
                environment[name] = value

    workspace = Path(environment.get("MN_MOLECULAR_DESIGN_STUDIO_HOME")
                     or Path.home() / ".local/share/mn-molecular-design-studio")
    settings_path = workspace / "settings.json"
    settings = json.loads(settings_path.read_text()) if settings_path.is_file() else {}
    results = settings.get("results_directory")
    if results:
        results_path = Path(results).expanduser().resolve()
        cluster_home = Path(environment.get("MDS_CLUSTER_HOME") or workspace / "cluster")
        storage_path = cluster_home / "storage-location.json"
        storage = json.loads(storage_path.read_text()) if storage_path.is_file() else {}
        if not results_path.is_dir():
            raise RuntimeError(f"Waiting for Studio Results at {results_path}.")
        if storage.get("root") == str(results_path):
            marker = results_path / ".studio-workstation"
            if not marker.is_file() or marker.read_text().strip() != storage.get("node_id"):
                raise RuntimeError(f"Waiting for the enrolled Studio Results volume at {results_path}.")

    # Docker can be a system service or a rootless user service. Check the
    # connection configured for Studio before the worker starts claiming jobs.
    subprocess.run(["docker", "info", "--format", "{{.ServerVersion}}"],
                   env=environment, stdout=subprocess.DEVNULL, check=True, timeout=10)
    command = [str(python), "-m", WORKER_MODULE, "--service"]
    if role == "controllers":
        command.append("--controllers")
    os.chdir(source)
    os.execve(python, command, environment)


def write_if_changed(destination, contents):
    if destination.is_file() and destination.read_text() == contents:
        return
    with tempfile.NamedTemporaryFile(mode="w", dir=destination.parent, delete=False) as handle:
        handle.write(contents)
        pending = Path(handle.name)
    pending.chmod(0o644)
    pending.replace(destination)


def install(enable_only):
    _, python = studio_api_process()
    directory = Path.home() / ".config/systemd/user"
    directory.mkdir(parents=True, exist_ok=True)
    if not unit_property(SCHEDULER_SERVICE, "FragmentPath") and not (directory / SCHEDULER_SERVICE).exists():
        executable = str(python).replace("\\", "\\\\").replace('"', '\\"').replace("%", "%%")
        write_if_changed(directory / SCHEDULER_SERVICE, SCHEDULER_UNIT.format(python=executable))
    write_if_changed(directory / "studio-scheduler-worker.py", Path(__file__).read_text())
    write_if_changed(directory / "studio-scheduler-worker@.service", WORKER_UNIT)
    subprocess.run(["systemctl", "--user", "daemon-reload"], check=True)
    command = ["systemctl", "--user", "enable"]
    if not enable_only:
        command.append("--now")
    subprocess.run([*command, SCHEDULER_SERVICE, *WORKER_SERVICES], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    installer = modes.add_parser("install", help="Install and enable the scheduler services.")
    installer.add_argument("--enable-only", action="store_true", help="Leave service activation to the operator.")
    modes.add_parser("jobs", help="Run the Studio calculation workers.")
    modes.add_parser("controllers", help="Run the Studio pipeline controllers.")
    args = parser.parse_args()
    try:
        if args.mode == "install":
            install(args.enable_only)
        else:
            start_worker(args.mode)
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        raise SystemExit(str(error)) from error


if __name__ == "__main__":
    main()
