# -------------------------------------------------------------
# file: python/tests/conftest.py
# -------------------------------------------------------------
# Shared fixtures and helpers for the gridpack pytest suite.
#
# Integration tests exercise the compiled pybind11 extension and are
# marked ``@pytest.mark.integration``.  Because :class:`gridpack.Session`
# is a process singleton (MPI/PETSc/GA can only be initialized once per
# process), integration tests that need a session run the payload in
# an *inner* Python subprocess and assert on stdout / exit code.  This
# also lets us cover the step-by-step DS path that terminates with
# ``os._exit(0)`` (upstream ``DSFullApp::~`` SEGV workaround).
# -------------------------------------------------------------

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path
from typing import List, Optional


def pytest_addoption(parser):
    parser.addoption(
        "--fail-on-skip", action="store_true", default=False,
        help="exit 1 if any test skipped: here a skip means mpiexec is "
             "missing or the extension did not build, so CI must not pass",
    )


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "integration: exercises the compiled gridpack._gridpack extension "
        "(needs GRIDPACK_DIR / a build)",
    )
    config.addinivalue_line(
        "markers",
        "mpi: needs mpiexec available on PATH",
    )


def pytest_sessionfinish(session, exitstatus):
    if not session.config.getoption("--fail-on-skip") or exitstatus != 0:
        return
    reporter = session.config.pluginmanager.get_plugin("terminalreporter")
    skipped = reporter.stats.get("skipped", []) if reporter else []
    if skipped:
        reporter.write_line(
            "--fail-on-skip: %d skipped, failing the run" % len(skipped),
            red=True)
        session.exitstatus = 1


# -------------------------------------------------------------
# Helpers
# -------------------------------------------------------------


def _source_root() -> Path:
    """GridPACK source tree holding the test inputs.

    ``GRIDPACK_TEST_DATA`` overrides it when the tests run from an install
    rather than from inside the source tree.
    """
    env = os.environ.get("GRIDPACK_TEST_DATA")
    if env:
        return Path(env).resolve()
    return Path(__file__).resolve().parents[2]


def _data_sets() -> Path:
    return _source_root() / "src/applications/data_sets"


def run_inline(
    body: str,
    *,
    cwd: Optional[Path] = None,
    mpi_np: int = 0,
    timeout: int = 120,
) -> subprocess.CompletedProcess:
    """Execute ``body`` as an inner Python script and return the result.

    Parameters
    ----------
    body : str
        Python source to write to a temp file and run.
    cwd : Path, optional
        Working directory for the subprocess.
    mpi_np : int, optional
        If > 0, launch under ``mpiexec -np <mpi_np>``.
    timeout : int, optional
        Kill the subprocess after this many seconds.
    """
    import tempfile

    with tempfile.NamedTemporaryFile(
        "w", suffix=".py", delete=False
    ) as fh:
        fh.write(textwrap.dedent(body))
        script = fh.name
    try:
        cmd: List[str] = []
        if mpi_np > 0:
            cmd.extend(["mpiexec", "-np", str(mpi_np)])
        cmd.extend([sys.executable, "-u", script])
        return subprocess.run(
            cmd,
            cwd=str(cwd) if cwd else None,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    finally:
        try:
            os.unlink(script)
        except OSError:
            pass


# -------------------------------------------------------------
# Fixtures
# -------------------------------------------------------------


import pytest


def _stage(dest: Path, *sources: Path) -> Path:
    """Copy ``sources`` into ``dest``, skipping if any is missing.

    The XMLs name their raw/dyr companions as bare filenames, so each case
    needs every file in one directory.
    """
    missing = [str(s) for s in sources if not s.exists()]
    if missing:
        pytest.skip("missing test data: " + ", ".join(missing))
    for s in sources:
        shutil.copy(s, dest / s.name)
    return dest


@pytest.fixture(scope="session")
def tests_data_dir(tmp_path_factory) -> Path:
    """IEEE-14 power flow inputs, staged into one directory."""
    d = _data_sets()
    return _stage(tmp_path_factory.mktemp("pf14"),
                  d / "input/powerflow/input_14.xml",
                  d / "raw/IEEE14.raw")


# ca.x on the in-repo input (FullBranchN1 + FullGeneratorN1), 2026-12-06.
CA_AUTO_N1_STATUS = {
    "BR_1_2_BL": "DIVERGENT", "BR_1_5_BL": "BRANCH VIOLATION",
    "BR_2_3_BL": "BRANCH VIOLATION", "BR_2_4_BL": "BRANCH VIOLATION",
    "BR_2_5_BL": "OK", "BR_3_4_BL": "OK", "BR_4_5_BL": "OK",
    "BR_4_7_BL": "OK", "BR_4_9_BL": "OK", "BR_5_6_BL": "BRANCH VIOLATION",
    "BR_6_11_BL": "OK", "BR_6_12_BL": "OK",
    "BR_6_13_BL": "BRANCH VIOLATION", "BR_7_8_BL": "OK",
    "BR_7_9_BL": "OK", "BR_9_10_BL": "BRANCH VIOLATION", "BR_9_14_BL": "OK",
    "BR_10_11_BL": "OK", "BR_12_13_BL": "OK", "BR_13_14_B1": "OK",
    "BR_13_14_B2": "OK", "BR_13_14_B3": "OK",
    "GN_1_1": "SLACK OVERLOAD", "GN_2_1": "OK", "GN_3_1": "OK",
    "GN_6_1": "OK", "GN_8_1": "OK",
}


@pytest.fixture
def ca_auto_case(tmp_path) -> Path:
    """The in-repo CA input as shipped: N-1 auto-generation, no list."""
    d = _data_sets()
    return _stage(tmp_path, d / "input/ca/input_14.xml",
                  d / "raw/IEEE14_ca.raw")


@pytest.fixture(scope="session")
def rated_raw() -> Path:
    """The in-repo IEEE-14 with synthetic line ratings.

    IEEE14.raw has rateA <= 0 on every branch, so it cannot exercise
    overloads at all.
    """
    d = _data_sets() / "raw"
    f = d / "IEEE14_PTIv33_rated.raw"
    if not f.exists():
        pytest.skip(f"missing {f}")
    return f


@pytest.fixture(scope="session")
def se_data_dir(tmp_path_factory) -> Path:
    """State-estimation IEEE-14 inputs, staged into one directory.

    The data_sets copies, as stes.x's ctest uses: the module's test copy of
    IEEE14_meas.xml spells every QIJ value <Values>, so none is read.
    """
    d = _data_sets()
    return _stage(tmp_path_factory.mktemp("se14"),
                  d / "input/se/input_14.xml", d / "raw/IEEE14.raw",
                  d / "measurements/IEEE14_meas.xml")


# The shipped contingencies_14.xml names circuits B1/B2/B3, but every branch
# in IEEE14.raw is "BL", so every contingency there comes back not-found.
# These hit the real network: three branches, one generator and one branch
# whose loss leaves no power flow solution.
_CA_CONTINGENCIES = """<?xml version="1.0" encoding="utf-8"?>
<ContingencyList>
  <Contingency_analysis>
    <Contingencies>
      <Contingency>
        <contingencyType>Line</contingencyType>
        <contingencyName>LINE_2_3</contingencyName>
        <contingencyLineBuses>2 3</contingencyLineBuses>
        <contingencyLineNames>BL</contingencyLineNames>
      </Contingency>
      <Contingency>
        <contingencyType>Line</contingencyType>
        <contingencyName>LINE_6_13</contingencyName>
        <contingencyLineBuses>6 13</contingencyLineBuses>
        <contingencyLineNames>BL</contingencyLineNames>
      </Contingency>
      <Contingency>
        <contingencyType>Line</contingencyType>
        <contingencyName>LINE_13_14</contingencyName>
        <contingencyLineBuses>13 14</contingencyLineBuses>
        <contingencyLineNames>BL</contingencyLineNames>
      </Contingency>
      <Contingency>
        <contingencyType>Generator</contingencyType>
        <contingencyName>GEN_2</contingencyName>
        <contingencyBuses>2</contingencyBuses>
        <contingencyGenerators>1</contingencyGenerators>
      </Contingency>
      <Contingency>
        <contingencyType>Line</contingencyType>
        <contingencyName>LINE_1_2</contingencyName>
        <contingencyLineBuses>1 2</contingencyLineBuses>
        <contingencyLineNames>BL</contingencyLineNames>
      </Contingency>
    </Contingencies>
  </Contingency_analysis>
</ContingencyList>
"""

# Statuses the five contingencies above produce at the default 0.9-1.1 band.
# Cross-checked against ca.x on the same inputs: it reports a Branch Violation
# for the first two, "No valid slack bus" for LINE_13_14 (setContingency
# leaves no reference bus, which is what found=False means here), no
# violation for GEN_2 and Divergent for LINE_1_2.
CA_EXPECTED_STATUS = {
    "LINE_2_3": "BRANCH VIOLATION",
    "LINE_6_13": "BRANCH VIOLATION",
    "LINE_13_14": "NOT FOUND",
    "GEN_2": "OK",
    "LINE_1_2": "DIVERGENT",
}


@pytest.fixture
def ca_case(tmp_path) -> Path:
    """A runnable CA case directory, returned as its path.

    Switches the in-repo input off FullBranchN1/FullGeneratorN1 onto a list.
    """
    data = _data_sets()
    cfg_src = data / "input/ca/input_14.xml"
    # The network the XML names.  IEEE14.raw used to be copied under this
    # name; it carries no branch ratings and less generation headroom, so
    # every contingency came back OK and the overload check was untested.
    raw_src = data / "raw/IEEE14_ca.raw"
    for f in (cfg_src, raw_src):
        if not f.exists():
            pytest.skip(f"missing {f}")

    cfg = cfg_src.read_text()
    cfg = cfg.replace("<FullBranchN1>true</FullBranchN1>",
                      "<FullBranchN1>false</FullBranchN1>")
    cfg = cfg.replace("<FullGeneratorN1>true</FullGeneratorN1>",
                      "<FullGeneratorN1>false</FullGeneratorN1>")
    marker = "<!-- Option 2: Auto-generate N-1 contingencies from network -->"
    assert marker in cfg, "CA input format changed; contingencyList not wired"
    cfg = cfg.replace(
        marker, "<contingencyList>contingencies.xml</contingencyList>")

    (tmp_path / "input_14.xml").write_text(cfg)
    (tmp_path / "contingencies.xml").write_text(_CA_CONTINGENCIES)
    shutil.copy(raw_src, tmp_path / "IEEE14_ca.raw")
    return tmp_path


@pytest.fixture(scope="session")
def dsf_data_dir(tmp_path_factory) -> Path:
    """9-bus/3-generator dynamic-simulation inputs, staged into one directory."""
    d = _data_sets()
    return _stage(tmp_path_factory.mktemp("dsf9"),
                  d / "input/ds/input_9b3g.xml",
                  d / "raw/9b3g.raw",
                  d / "dyr/9b3g.dyr")


@pytest.fixture(scope="session")
def has_mpiexec() -> bool:
    return shutil.which("mpiexec") is not None


@pytest.fixture
def require_mpiexec(has_mpiexec) -> None:
    if not has_mpiexec:
        import pytest as _pytest
        _pytest.skip("mpiexec not on PATH")
