"""Long-lived Docker containers for the AUSPEX and Haruspex steps.

The original pipeline ran AUSPEX and Haruspex as locally installed programs.
Here each runs from a Docker image (built by ``scripts/setup_validation_containers.sh``)
that is started once per ``run_pipeline`` call and reused through
``docker exec`` for every entry:

* the image is started idle (``--entrypoint sleep infinity``);
* ``mount_root`` (the repository root) is bind-mounted at the same path
  inside the container, so host paths can be passed to the tool unchanged;
* the image's own ENTRYPOINT is prepended to every exec, so callers only pass
  the tool's arguments;
* the container starts lazily, on the first ``exec``.

Example::

    with ContainerService("auspex:amd64", "linux/amd64", repo_root) as service:
        service.exec(["--directory", out_dir, mtz], workdir=out_dir)
"""

from __future__ import annotations

import atexit
import json
import logging
import os
import subprocess
import uuid
from pathlib import Path

logger = logging.getLogger("xtal_validation.orchestrator.docker")


class DockerServiceError(RuntimeError):
    """Docker is missing, the image is unknown, or a command timed out."""


class ContainerService:
    """One idle container of ``image`` that runs tool commands on demand.

    Args:
        image: Image tag, e.g. ``"auspex:amd64"``.
        platform: Docker platform, e.g. ``"linux/amd64"``.
        mount_root: Host directory mounted at the same path in the container.
        env: Extra environment variables for the container.
        name: Container name (default: a unique ``xtal-<image>-<id>``).
        run_args: Extra ``docker run`` arguments, e.g. ``["--gpus", "all"]``.
    """

    def __init__(self, image, platform, mount_root, env=None, name=None, run_args=()):
        self.image = image
        self.platform = platform
        self.mount_root = Path(mount_root).resolve()
        self.name = name or f"xtal-{image.split(':')[0].replace('/', '_')}-{uuid.uuid4().hex[:8]}"
        self.env = {"HOME": "/tmp", "MPLCONFIGDIR": "/tmp/mpl", "MPLBACKEND": "Agg", **(env or {})}
        self.run_args = list(run_args)
        self._entrypoint = None

    def __enter__(self):
        return self  # the container starts on the first exec()

    def __exit__(self, *exc):
        self.stop()

    def _docker(self, args, **kwargs):
        try:
            return subprocess.run(["docker", *args], capture_output=True, text=True, **kwargs)
        except FileNotFoundError:
            raise DockerServiceError("docker executable not found") from None

    def is_running(self) -> bool:
        """Whether this service's container is currently running."""
        process = self._docker(["inspect", "-f", "{{.State.Running}}", self.name])
        return process.returncode == 0 and process.stdout.strip() == "true"

    def _image_id(self) -> str:
        """Resolve the tag to an image ID.

        Docker Desktop's containerd image store can fail ``image inspect`` by
        tag although ``docker images`` lists the tag; lookups by ID work.
        """
        image_id = self._docker(["images", "-q", self.image]).stdout.split()
        if not image_id:
            raise DockerServiceError(
                f"Docker image {self.image} not found; run scripts/setup_validation_containers.sh"
            )
        return image_id[0]

    def start(self) -> None:
        """Start the idle container unless it is already running.

        Raises:
            DockerServiceError: If the image is missing or cannot be started.
        """
        if self.is_running():
            return
        image_id = self._image_id()
        inspect = self._docker(["image", "inspect", "-f", "{{json .Config.Entrypoint}}", image_id])
        self._entrypoint = json.loads(inspect.stdout.strip() or "null") or []
        root = str(self.mount_root)
        command = ["run", "-d", "--rm", "--name", self.name, "--platform", self.platform,
                   "--user", f"{os.getuid()}:{os.getgid()}", "--entrypoint", "sleep",
                   "-v", f"{root}:{root}", "-w", root]
        for key, value in self.env.items():
            command += ["-e", f"{key}={value}"]
        command += self.run_args
        process = self._docker([*command, image_id, "infinity"])
        if process.returncode != 0:
            raise DockerServiceError(f"Could not start {self.image}: {process.stderr.strip()[-500:]}")
        atexit.register(self.stop)  # safety net if the caller never leaves the with-block
        logger.info("Started container %s (%s)", self.name, self.image)

    def stop(self) -> None:
        """Stop the container (``--rm`` removes it); errors are ignored."""
        self._docker(["stop", "-t", "2", self.name])

    def check_inside(self, *paths) -> None:
        """Ensure paths are under the mount root, i.e. visible in the container.

        Args:
            *paths: Host paths to check.

        Raises:
            DockerServiceError: If a path lies outside ``mount_root``.
        """
        for path in paths:
            try:
                Path(path).resolve().relative_to(self.mount_root)
            except ValueError:
                raise DockerServiceError(f"{path} is outside the container mount root {self.mount_root}") from None

    def exec(self, args, workdir=None, timeout=None) -> subprocess.CompletedProcess:
        """Run the image's entrypoint with ``args`` inside the container.

        Args:
            args: Arguments for the tool (the entrypoint is added).
            workdir: Working directory inside the container (default: mount root).
            timeout: Seconds before the command is abandoned.

        Returns:
            The completed process (text mode). A non-zero exit status is not
            raised; callers check ``returncode``.

        Raises:
            DockerServiceError: On timeout (the container is stopped and the
                next ``exec`` restarts it) or if ``workdir`` is not mounted.
        """
        self.start()
        workdir = Path(workdir).resolve() if workdir else self.mount_root
        self.check_inside(workdir)
        command = ["exec", "-w", str(workdir), self.name, *self._entrypoint, *map(str, args)]
        logger.info("%s exec: %s", self.name, " ".join(command[4:]))
        try:
            return self._docker(command, timeout=timeout)
        except subprocess.TimeoutExpired:
            self.stop()
            raise DockerServiceError(f"{self.image} timed out after {timeout}s") from None


def run_tool(service, image, platform, args, workdir, *, inputs=(), timeout=None, ignore=(), run_args=()):
    """Run a containerised tool once and report which files it wrote.

    Args:
        service: A running ``ContainerService`` to reuse, or ``None`` to start a
            temporary container mounted at the common parent of ``inputs`` and
            ``workdir``.
        image: Image tag (used only for a temporary container).
        platform: Docker platform (used only for a temporary container).
        args: Tool arguments.
        workdir: Output directory; created if missing.
        inputs: Input paths, used to choose the temporary mount root.
        timeout: Seconds before the tool is abandoned.
        ignore: File names to leave out of the result.
        run_args: Extra ``docker run`` arguments for a temporary container.

    Returns:
        ``(process, written)``: the completed process and the sorted files in
        ``workdir`` that are new or changed.

    Raises:
        RuntimeError: If Docker fails or the tool exits with a non-zero status.
    """
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)

    def snapshot():
        return {p: p.stat().st_mtime_ns for p in workdir.iterdir() if p.is_file()}

    own = service is None
    if own:
        service = ContainerService(image, platform, os.path.commonpath([str(workdir), *map(str, inputs)]),
                                   run_args=run_args)
    before = snapshot()
    try:
        process = service.exec(args, workdir=workdir, timeout=timeout)
    except DockerServiceError as exc:
        raise RuntimeError(str(exc)) from exc
    finally:
        if own:
            service.stop()
    if process.returncode != 0:
        detail = (process.stderr or process.stdout or "").strip()[-1500:]
        raise RuntimeError(f"{image} exited with code {process.returncode}: {detail}")
    written = sorted(p for p, stamp in snapshot().items() if before.get(p) != stamp and p.name not in ignore)
    return process, written


def image_missing(image: str, build_hint: str) -> str | None:
    """Why a Docker image cannot be used, if it cannot.

    Args:
        image: Image tag, e.g. ``"auspex:amd64"``.
        build_hint: How to build it, appended to the reason.

    Returns:
        A reason, or ``None`` if Docker runs and has the image.
    """
    try:
        info = subprocess.run(["docker", "info"], capture_output=True, text=True, timeout=30)
    except FileNotFoundError:
        return "Docker is not installed"
    except subprocess.TimeoutExpired:
        return "Docker does not respond"
    if info.returncode != 0:
        return "Docker is not running (start Docker Desktop on macOS)"
    found = subprocess.run(["docker", "images", "-q", image], capture_output=True, text=True, timeout=30)
    return None if found.stdout.strip() else f"Docker image {image} not found; build it with {build_hint}"
