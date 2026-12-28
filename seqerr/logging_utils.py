"""Timestamped stdout logging shared by CLI workflows and external tools."""
from __future__ import annotations

import shlex
import subprocess
import sys
import threading
import time
from datetime import datetime
from typing import IO, Sequence

_QUIET = False
_OUTPUT_LOCK = threading.Lock()


def configure_logging(quiet: bool = False) -> None:
    global _QUIET
    _QUIET = quiet


def timestamp() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def _emit(level: str, message: str, force: bool = False) -> None:
    if not _QUIET or force:
        with _OUTPUT_LOCK:
            print(f"{timestamp()} {level} {message}", file=sys.stdout, flush=True)


def progress(message: str) -> None:
    _emit("INFO", message)


def summary(message: str) -> None:
    _emit("SUMMARY", message, force=True)


def summary_block(text: str) -> None:
    for line in text.splitlines():
        summary(line)


def warning(message: str) -> None:
    _emit("WARNING", message, force=True)


def error(message: str) -> None:
    _emit("ERROR", message, force=True)


def _log_tool_output(prefix: str, output: str, failed: bool) -> None:
    for line in output.splitlines():
        external_line(prefix, line, failed=failed)


def external_line(prefix: str, line: str, failed: bool = False) -> None:
    is_warning = "warning" in line.lower() or "error" in line.lower()
    if failed:
        error(f"{prefix} {line}")
    elif is_warning:
        warning(f"{prefix} {line}")
    else:
        _emit("TOOL", f"{prefix} {line}")


def run_external(
    command: Sequence[str],
    *,
    stdout: IO | int | None = None,
    check: bool = True,
    prefix: str | None = None,
    cwd: str | None = None,
) -> subprocess.CompletedProcess:
    """Run a tool without mixing diagnostics into a data output stream."""
    label = prefix or command[0]
    progress(f"command start [{label}]: {shlex.join(map(str, command))}")
    started = time.monotonic()
    if stdout is None:
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, cwd=cwd)
        output = result.stdout or ""
    else:
        result = subprocess.run(command, stdout=stdout, stderr=subprocess.PIPE,
                                text=True, cwd=cwd)
        output = result.stderr or ""
    _log_tool_output(label, output, result.returncode != 0)
    duration = time.monotonic() - started
    if result.returncode:
        error(f"command failed [{label}]: exit_status={result.returncode} duration={duration:.2f}s")
        if check:
            raise subprocess.CalledProcessError(result.returncode, command, output=output)
    else:
        progress(f"command complete [{label}]: exit_status=0 duration={duration:.2f}s")
    return result


def run_external_pipeline(left: Sequence[str], right: Sequence[str],
                          *, prefix: str) -> tuple[int, int]:
    """Pipe one tool's data stdout to another while logging only diagnostics."""
    progress(f"command start [{prefix}]: {shlex.join(map(str, left))} | "
             f"{shlex.join(map(str, right))}")
    started = time.monotonic()
    producer = subprocess.Popen(left, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                text=True, bufsize=1)
    try:
        consumer = subprocess.Popen(right, stdin=producer.stdout, stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE, text=True, bufsize=1)
    except BaseException:
        producer.stdout.close()
        producer.terminate()
        producer.wait()
        raise
    producer.stdout.close()
    outputs: dict[str, list[str]] = {
        "bwa": [], "samtools": [], "samtools-stdout": [],
    }

    def drain(name: str, stream) -> None:
        for line in stream:
            line = line.rstrip("\r\n")
            outputs[name].append(line)
            is_warning = "warning" in line.lower() or "error" in line.lower()
            if is_warning:
                warning(f"[{prefix}:{name}] {line}")
            elif not _QUIET:
                _emit("TOOL", f"[{prefix}:{name}] {line}")

    threads = [
        threading.Thread(target=drain, args=("bwa", producer.stderr), daemon=True),
        threading.Thread(target=drain, args=("samtools", consumer.stderr), daemon=True),
        threading.Thread(target=drain, args=("samtools-stdout", consumer.stdout), daemon=True),
    ]
    for thread in threads:
        thread.start()
    consumer_status = consumer.wait()
    producer_status = producer.wait()
    for thread in threads:
        thread.join()
    duration = time.monotonic() - started
    if producer_status or consumer_status:
        for name, lines in outputs.items():
            if _QUIET:
                for line in lines:
                    error(f"[{prefix}:{name}] {line}")
        error(f"command failed [{prefix}]: bwa_exit={producer_status} "
              f"samtools_exit={consumer_status} duration={duration:.2f}s")
    else:
        progress(f"command complete [{prefix}]: bwa_exit=0 samtools_exit=0 "
                 f"duration={duration:.2f}s")
    return producer_status, consumer_status
