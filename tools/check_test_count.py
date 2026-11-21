#!/usr/bin/env python3
"""Check that the documented test count matches the number of tests collected.

The repository quotes its test count in two places that a reader will take
at face value: the live claim in ``README.md`` and the most recent row of
the verification record in ``docs/RESULTS.md``. Both drift silently as soon
as a test is added or removed, and a stale count reads exactly like a
fresh one. This script compares the quoted counts with the number of tests
pytest actually collects and fails when they disagree.

Run it from the repository root:

    python tools/check_test_count.py

It is deliberately a standalone script rather than a test: a test would
itself be collected and would change the number it checks.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parent.parent
README_PATH = REPOSITORY_ROOT / "README.md"
RESULTS_PATH = REPOSITORY_ROOT / "docs" / "RESULTS.md"

COLLECTED_PATTERN = re.compile(r"^(\d+) tests? collected", re.MULTILINE)
README_COUNT_PATTERN = re.compile(r"(\d+)/(\d+) tests pass")
README_SAME_COUNT_PATTERN = re.compile(r"gives the same (\d+)\s+tests")
VERIFICATION_ROW_PATTERN = re.compile(
    r"^\|\s*(\d{4}-\d{2}-\d{2})\s*\|.*?(\d+)/(\d+) tests pass.*$", re.MULTILINE
)


def collect_test_count():
    """Return the number of tests pytest collects in this repository.

    Returns:
        The number of collected tests.

    Raises:
        RuntimeError: If pytest fails or its summary cannot be parsed.
    """
    completed = subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q"],
        cwd=str(REPOSITORY_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            "pytest --collect-only failed with exit code "
            f"{completed.returncode}:\n{completed.stdout.strip()}"
        )
    counts = COLLECTED_PATTERN.findall(completed.stdout)
    if not counts:
        raise RuntimeError(
            "could not read a test count from the pytest summary:\n"
            f"{completed.stdout.strip()}"
        )
    return int(counts[-1])


def read_text(path):
    """Return the contents of ``path`` as text.

    Args:
        path: Path of the file to read.

    Returns:
        The file contents.

    Raises:
        RuntimeError: If the file cannot be read.
    """
    try:
        return path.read_text(encoding="utf-8")
    except OSError as error:
        raise RuntimeError(f"could not read {path}: {error}") from error


def readme_counts(text):
    """Return the test counts quoted in ``README.md``.

    Args:
        text: The contents of ``README.md``.

    Returns:
        A list of ``(description, count)`` pairs.

    Raises:
        RuntimeError: If the README quotes no test count at all.
    """
    counts = []
    for passed, total in README_COUNT_PATTERN.findall(text):
        if passed != total:
            raise RuntimeError(
                f"README.md quotes '{passed}/{total} tests pass'; the two numbers "
                "must be equal"
            )
        counts.append(("README.md test-count claim", int(passed)))
    for count in README_SAME_COUNT_PATTERN.findall(text):
        counts.append(("README.md unittest-compatibility claim", int(count)))
    if not counts:
        raise RuntimeError(
            "README.md quotes no test count, so the documented count cannot be "
            "checked; expected a phrase such as 'N/N tests pass'"
        )
    return counts


def results_counts(text):
    """Return the test count quoted by the newest verification-record row.

    Older rows are the historical record of the revisions they were run
    against and are deliberately not checked.

    Args:
        text: The contents of ``docs/RESULTS.md``.

    Returns:
        A list of ``(description, count)`` pairs.

    Raises:
        RuntimeError: If the verification record is missing or malformed.
    """
    rows = VERIFICATION_ROW_PATTERN.findall(text)
    if not rows:
        raise RuntimeError(
            "docs/RESULTS.md has no verification-record row quoting a test "
            "count; expected a dated table row such as "
            "'| 2026-01-01 | `main` | full suite | N/N tests pass | ... |'"
        )
    newest_date = max(row[0] for row in rows)
    newest = [row for row in rows if row[0] == newest_date]
    counts = []
    for _, passed, total in newest:
        if passed != total:
            raise RuntimeError(
                f"docs/RESULTS.md verification row {newest_date} quotes "
                f"'{passed}/{total} tests pass'; the two numbers must be equal"
            )
        counts.append((f"docs/RESULTS.md verification row {newest_date}", int(passed)))
    return counts


def main():
    """Compare the documented test counts with the collected test count.

    Returns:
        ``0`` when every documented count matches, ``1`` otherwise.
    """
    try:
        collected = collect_test_count()
        if collected == 0:
            print(
                "FAIL: pytest collected 0 tests, so the documented test count "
                "cannot be verified.",
                file=sys.stderr,
            )
            return 1
        documented = readme_counts(read_text(README_PATH))
        documented += results_counts(read_text(RESULTS_PATH))
    except RuntimeError as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1

    mismatches = [
        (description, count)
        for description, count in documented
        if count != collected
    ]
    if mismatches:
        print(
            f"FAIL: the documented test count does not match the {collected} "
            "tests pytest collects:",
            file=sys.stderr,
        )
        for description, count in mismatches:
            print(f"  {description}: {count} != {collected}", file=sys.stderr)
        return 1

    for description, count in documented:
        print(f"OK: {description}: {count}")
    print(f"OK: pytest collects {collected} tests")
    return 0


if __name__ == "__main__":
    sys.exit(main())
