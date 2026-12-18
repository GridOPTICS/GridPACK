# -------------------------------------------------------------
# file: python/tests/test_powerflow.py
# -------------------------------------------------------------
# PowerFlow integration tests: IEEE 14 bus + reference solution.
# Each test drives a subprocess so we get a fresh gridpack.Session
# (Session is a process singleton).
# -------------------------------------------------------------

import re

import pytest

from .conftest import run_inline


BUS5_VMAG_REF = 1.01951386
BUS5_ANGLE_REF = -8.773854
TOL = 1e-5


@pytest.mark.integration
def test_powerflow_ieee14_serial(tests_data_dir):
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "input_14.xml", suppress_output=True)
            result = pf.solve()
            vmag, angle = result.get_bus_solution(5)
            print(f"BUS5_VMAG={vmag}")
            print(f"BUS5_ANGLE={angle}")
        """,
        cwd=tests_data_dir,
    )
    assert r.returncode == 0, (
        f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    )
    vmag = _parse_float(r.stdout, "BUS5_VMAG=")
    angle = _parse_float(r.stdout, "BUS5_ANGLE=")
    assert abs(vmag - BUS5_VMAG_REF) < TOL
    assert abs(angle - BUS5_ANGLE_REF) < TOL


@pytest.mark.integration
@pytest.mark.mpi
def test_powerflow_ieee14_mpi2(tests_data_dir, require_mpiexec):
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "input_14.xml", suppress_output=True)
            result = pf.solve()
            if s.rank == 0:
                vmag, angle = result.get_bus_solution(5)
                print(f"BUS5_VMAG={vmag}")
                print(f"BUS5_ANGLE={angle}")
        """,
        cwd=tests_data_dir,
        mpi_np=2,
    )
    assert r.returncode == 0, (
        f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    )
    vmag = _parse_float(r.stdout, "BUS5_VMAG=")
    angle = _parse_float(r.stdout, "BUS5_ANGLE=")
    assert abs(vmag - BUS5_VMAG_REF) < TOL
    assert abs(angle - BUS5_ANGLE_REF) < TOL


def _parse_float(text: str, prefix: str) -> float:
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(prefix):
            return float(line[len(prefix):])
    raise AssertionError(f"'{prefix}' not found in output:\n{text}")


# -------------------------------------------------------------
# Q limits: bus 8 Qmax cut from 24 to 10 Mvar so the limit binds.
# -------------------------------------------------------------

_GEN8 = ("     8,'1 ',     0.000,    17.400,    24.000,    -6.000,")
_QMAX8 = 10.0


def _qmax8_case(tests_data_dir, tmp_path, qlim):
    raw = (tests_data_dir / "IEEE14.raw").read_text()
    assert _GEN8 in raw, "IEEE14.raw bus 8 generator changed; update the test"
    (tmp_path / "IEEE14.raw").write_text(raw.replace(
        _GEN8, "     8,'1 ',     0.000,    17.400,    %.3f,    -6.000," % _QMAX8))
    xml = (tests_data_dir / "input_14.xml").read_text()
    xml = xml.replace("<maxIteration>",
                      "<qlim>%s</qlim>\n    <maxIteration>" % str(qlim).lower(), 1)
    (tmp_path / "q8_14.xml").write_text(xml)
    return tmp_path


def _solve_q8(cwd):
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "q8_14.xml", suppress_output=True)
            result = pf.solve()
            g8 = [g for g in result.generators() if g["busId"] == 8][0]
            print(f"CONVERGED={result.converged}")
            print(f"Q8={g8['qGen']}")
            print(f"V8={result.get_bus_solution(8)[0]}")
        """,
        cwd=cwd,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "CONVERGED=True" in r.stdout
    return _parse_float(r.stdout, "Q8="), _parse_float(r.stdout, "V8=")


@pytest.mark.integration
def test_qlim_holds_a_generator_at_its_limit(tests_data_dir, tmp_path):
    q8, v8 = _solve_q8(_qmax8_case(tests_data_dir, tmp_path, qlim=True))
    assert abs(q8 - _QMAX8) < 1e-3, "Q8 = %g Mvar, Qmax %g" % (q8, _QMAX8)
    assert v8 < 1.09 - 1e-3, "V8 = %g should fall below its 1.09 setpoint" % v8


@pytest.mark.integration
def test_qlim_false_lets_q_exceed_the_limit(tests_data_dir, tmp_path):
    q8, v8 = _solve_q8(_qmax8_case(tests_data_dir, tmp_path, qlim=False))
    assert q8 > _QMAX8 + 1.0, "Q8 = %g Mvar with qlim off" % q8
    assert abs(v8 - 1.09) < 1e-4, "V8 = %g held at its setpoint" % v8


@pytest.mark.integration
def test_qg_at_qmax_with_v_above_vs_is_reported(tests_data_dir, tmp_path):
    # Bus 8 saved at V 1.10 > VS 1.09 with QG at QMAX: pinned at QMIN.
    raw = (tests_data_dir / "IEEE14.raw").read_text()
    bus8 = "   1,1.09000, -13.3600,'BUS-8"
    assert bus8 in raw and _GEN8 in raw
    raw = raw.replace(bus8, "   1,1.10000, -13.3600,'BUS-8").replace(
        _GEN8, "     8,'1 ',     0.000,    24.000,    24.000,    -6.000,")
    (tmp_path / "IEEE14.raw").write_text(raw)
    (tmp_path / "q8_14.xml").write_text((tests_data_dir / "input_14.xml").read_text())
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            PowerFlow(s, "q8_14.xml", suppress_output=True).solve(strict=False)
        """,
        cwd=tmp_path,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert r.stdout.count("Bus 8 model inconsistency") == 1, r.stdout
    assert "starts as PQ at QMIN" in r.stdout


@pytest.mark.integration
def test_warm_start_holds_vs_and_reports_saved_vm(tests_data_dir, tmp_path):
    # Bus 8 saved at V 1.08, VS 1.09, QG inside its limits: holds 1.09, warns once.
    raw = (tests_data_dir / "IEEE14.raw").read_text()
    bus8 = "   1,1.09000, -13.3600,'BUS-8"
    assert bus8 in raw
    (tmp_path / "IEEE14.raw").write_text(
        raw.replace(bus8, "   1,1.08000, -13.3600,'BUS-8"))
    (tmp_path / "q8_14.xml").write_text(
        (tests_data_dir / "input_14.xml").read_text())
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            result = PowerFlow(s, "q8_14.xml", suppress_output=True).solve()
            print(f"V8={result.get_bus_solution(8)[0]}")
        """,
        cwd=tmp_path,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert abs(_parse_float(r.stdout, "V8=") - 1.09) < 1e-5
    assert r.stdout.count("Bus 8 saved VM 1.08000 differs from VS 1.09000") == 1, r.stdout


@pytest.mark.integration
def test_qlim_with_ireg_set_to_own_bus(tmp_path):
    # 240-bus WECC: every IREG names its own bus; 3731 is scheduled at
    # -142.653 Mvar, below its -121 Mvar Qmin.
    from .conftest import _data_sets, _stage
    d = _data_sets()
    _stage(tmp_path, d / "input/powerflow/input_240_v36.xml",
           d / "raw/240busWECC_2018_PSS_PQLoad_fixedshunt_noremotebus_yuan_v36.raw")
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            result = PowerFlow(s, "input_240_v36.xml", suppress_output=True).solve()
            g = [x for x in result.generators() if x["busId"] == 3731][0]
            print(f"Q3731={g['qGen']}")
            print(f"V3731={result.get_bus_solution(3731)[0]}")
        """,
        cwd=tmp_path,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert abs(_parse_float(r.stdout, "Q3731=") + 121.0) < 1e-3
    assert _parse_float(r.stdout, "V3731=") > 1.0 + 1e-3
    # The inconsistent record is reported once.
    assert r.stdout.count("Bus 3731 model inconsistency") == 1, r.stdout


# -------------------------------------------------------------
# Convergence reporting
# -------------------------------------------------------------
# Divergence is manufactured by capping maxIteration rather than shipping
# an ill-conditioned case; what is under test is the reporting path.


def _capped_case(tests_data_dir, tmp_path, max_iteration=1):
    """Copy input_14.xml into tmp_path with maxIteration capped."""
    import shutil

    shutil.copy(tests_data_dir / "IEEE14.raw", tmp_path / "IEEE14.raw")
    xml = (tests_data_dir / "input_14.xml").read_text()
    assert "<maxIteration>50</maxIteration>" in xml, (
        "input_14.xml no longer has maxIteration=50; update this helper"
    )
    xml = xml.replace(
        "<maxIteration>50</maxIteration>",
        f"<maxIteration>{max_iteration}</maxIteration>",
    )
    (tmp_path / "capped_14.xml").write_text(xml)
    return tmp_path


@pytest.mark.integration
def test_converged_result_reports_convergence(tests_data_dir):
    """A converged solve exposes summary, iterations and mismatch."""
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "input_14.xml", suppress_output=True)
            result = pf.solve()
            print(f"CONVERGED={result.converged}")
            print(f"ITERATIONS={result.iterations}")
            print(f"HAS_SUMMARY={result.convergence is not None}")
            print(f"PER_ITER={len(result.convergence.perIteration)}")
            print(f"WORST_Q_BUS={result.mismatch.maxQBus}")
        """,
        cwd=tests_data_dir,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "CONVERGED=True" in r.stdout
    assert "ITERATIONS=2" in r.stdout
    assert "HAS_SUMMARY=True" in r.stdout
    assert "PER_ITER=2" in r.stdout


@pytest.mark.integration
def test_diverged_raises_by_default(tests_data_dir, tmp_path):
    """strict defaults to True, so a capped solve raises."""
    d = _capped_case(tests_data_dir, tmp_path)
    r = run_inline(
        """
        from gridpack import Session, PowerFlow, PowerFlowDiverged, GridPACKError
        with Session() as s:
            pf = PowerFlow(s, "capped_14.xml", suppress_output=True)
            try:
                pf.solve()
                print("RAISED=no")
            except PowerFlowDiverged as e:
                print(f"RAISED=yes")
                print(f"IS_GRIDPACK_ERROR={isinstance(e, GridPACKError)}")
                print(f"ITERATIONS={e.iterations}")
                print(f"TOLERANCE={e.tolerance}")
                print(f"MAX_ITERATION={e.max_iteration}")
                print(f"HAS_MISMATCH={e.mismatch is not None}")
                # message must carry numbers, not just "diverged"
                m = str(e)
                print(f"MSG_HAS_TOL={'tolerance' in m}")
                print(f"MSG_HAS_BUS={'bus' in m}")
        """,
        cwd=d,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "RAISED=yes" in r.stdout
    assert "IS_GRIDPACK_ERROR=True" in r.stdout
    assert "ITERATIONS=1" in r.stdout
    assert "MAX_ITERATION=1" in r.stdout
    assert "HAS_MISMATCH=True" in r.stdout
    assert "MSG_HAS_TOL=True" in r.stdout
    assert "MSG_HAS_BUS=True" in r.stdout


@pytest.mark.integration
def test_diverged_strict_false_returns_result(tests_data_dir, tmp_path):
    """strict=False hands back the unconverged result for inspection."""
    d = _capped_case(tests_data_dir, tmp_path)
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "capped_14.xml", suppress_output=True)
            result = pf.solve(strict=False)
            print(f"CONVERGED={result.converged}")
            print(f"ITERATIONS={result.iterations}")
            print(f"WORST_Q_BUS={result.mismatch.maxQBus}")
            print(f"REPR_SAYS_DIVERGED={'DIVERGED' in repr(result)}")
        """,
        cwd=d,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "CONVERGED=False" in r.stdout
    assert "ITERATIONS=1" in r.stdout
    assert "REPR_SAYS_DIVERGED=True" in r.stdout


@pytest.mark.integration
def test_nonlinear_path_reports_via_solver_return(tests_data_dir):
    """nl_solve populates no summary, so the verdict is its return value.

    Reading the summary here would report converged=False for a run that
    converged.
    """
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "input_14.xml", suppress_output=True)
            result = pf.solve(nonlinear=True)      # strict=True must not fire
            print(f"CONVERGED={result.converged}")
            print(f"SUMMARY_IS_NONE={result.convergence is None}")
            print(f"ITERATIONS_IS_NONE={result.iterations is None}")
            print(f"MISMATCH_IS_NONE={result.mismatch is None}")
        """,
        cwd=tests_data_dir,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "CONVERGED=True" in r.stdout
    assert "SUMMARY_IS_NONE=True" in r.stdout
    assert "ITERATIONS_IS_NONE=True" in r.stdout
    assert "MISMATCH_IS_NONE=True" in r.stdout


@pytest.mark.integration
@pytest.mark.mpi
def test_diverged_raises_on_every_rank(tests_data_dir, tmp_path, require_mpiexec):
    """Every rank must raise, or MPI code deadlocks in the handler.

    The verdict is globally reduced, so diagnostics must match per rank.
    """
    d = _capped_case(tests_data_dir, tmp_path)
    r = run_inline(
        """
        from gridpack import Session, PowerFlow, PowerFlowDiverged
        with Session() as s:
            pf = PowerFlow(s, "capped_14.xml", suppress_output=True)
            try:
                pf.solve()
                print(f"RANK{s.rank}=no-raise")
            except PowerFlowDiverged as e:
                print(f"RANK{s.rank}=raised tol={e.final_tolerance:.12e} "
                      f"iters={e.iterations} qbus={e.mismatch.maxQBus}")
        """,
        cwd=d,
        mpi_np=2,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    lines = {}
    for line in r.stdout.splitlines():
        line = line.strip()
        for rank in (0, 1):
            if line.startswith(f"RANK{rank}="):
                lines[rank] = line[len(f"RANK{rank}="):]
    assert set(lines) == {0, 1}, f"missing a rank in:\n{r.stdout}"
    assert "no-raise" not in lines[0] and "no-raise" not in lines[1], (
        f"a rank did not raise -- collective hazard:\n{r.stdout}"
    )
    assert lines[0] == lines[1], (
        f"ranks disagree on the diagnostic:\n  0: {lines[0]}\n  1: {lines[1]}"
    )


@pytest.mark.parametrize(
    "raw,expected",
    [
        ("true", True), ("True", True), ("TRUE", True), ("yes", True),
        ("on", True), ("1", True),
        ("false", False), ("False", False), ("no", False), ("off", False),
        ("0", False), ("", False), (None, False),
        ("  true  ", True), ("  false ", False),
        ("nonsense", False),          # unrecognized -> default
        (True, True), (False, False),
    ],
)
def test_xml_bool_coercion(raw, expected):
    """XML scalars are strings, so bool("false") would be True."""
    from gridpack.powerflow import _xml_bool
    assert _xml_bool(raw) is expected


def test_xml_number_coercion():
    from gridpack.powerflow import _xml_number
    assert _xml_number("1.0e-6", float) == 1.0e-6
    assert _xml_number(" 50 ", int) == 50
    assert _xml_number(None, float) is None
    assert _xml_number("abc", float) is None
    assert _xml_number("abc", float, default=2.0) == 2.0


# -------------------------------------------------------------
# Gathered network tables
# -------------------------------------------------------------
# buses()/branches()/generators() allgather and sort, so their output must
# not depend on the rank count.  The tests below pin that down, and check
# the violation criteria against the C++ checks as an oracle.


def _rated_case(tests_data_dir, tmp_path, rated_raw, scale=None):
    """Build a case in tmp_path from the rated IEEE-14.

    ``scale`` multiplies branch RATEA/B/C; the base case peaks at 84%,
    so scaling down is how an overload is manufactured.
    """
    import re

    raw = rated_raw.read_text().splitlines(True)
    if scale is not None:
        out, in_branch = [], False
        for ln in raw:
            if "BEGIN BRANCH DATA" in ln:
                in_branch = True
            elif "END OF BRANCH DATA" in ln:
                in_branch = False
            elif in_branch and "," in ln:
                f = ln.split(",")
                if len(f) > 8:
                    for i in (6, 7, 8):
                        f[i] = "%8.2f" % (float(f[i]) * scale)
                    ln = ",".join(f)
            out.append(ln)
        raw = out
    (tmp_path / "case.raw").write_text("".join(raw))

    xml = (tests_data_dir / "input_14.xml").read_text()
    xml, n = re.subn(
        r"<networkConfiguration>[^<]*</networkConfiguration>",
        "<networkConfiguration> case.raw </networkConfiguration>",
        xml,
    )
    assert n == 1, "input_14.xml networkConfiguration no longer matches"
    (tmp_path / "case.xml").write_text(xml)
    return tmp_path


_TABLE_DUMP = """
    import json
    from gridpack import Session, PowerFlow
    with Session() as s:
        pf = PowerFlow(s, "{xml}", suppress_output=True)
        r = pf.solve()
        buses, branches, gens = r.buses(), r.branches(), r.generators()
        if s.rank == 0:
            print("COUNTS=%d,%d,%d" % (len(buses), len(branches), len(gens)))
            print("BUSES=" + json.dumps(buses, sort_keys=True))
            print("BRANCHES=" + json.dumps(branches, sort_keys=True))
            print("GENS=" + json.dumps(gens, sort_keys=True))
"""


@pytest.mark.integration
def test_gathered_tables_serial(tests_data_dir):
    """Every bus, branch and generator comes back with all its columns."""
    r = run_inline(_TABLE_DUMP.format(xml="input_14.xml"), cwd=tests_data_dir)
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "COUNTS=14,20,5" in r.stdout

    import json
    buses = json.loads(_extract(r.stdout, "BUSES="))
    assert {b["busId"] for b in buses} == set(range(1, 15))
    assert [b["busId"] for b in buses] == sorted(b["busId"] for b in buses)
    # Full column set, not just the legacy vmag/vangle view.
    assert set(buses[0]) == {
        "busId", "name", "type", "area", "zone", "baseKV", "voltage",
        "angle", "pInjection", "qInjection", "pLoad", "qLoad", "pGen",
        "qGen", "shuntMvar",
    }
    branches = json.loads(_extract(r.stdout, "BRANCHES="))
    assert set(branches[0]) == {
        "fromBus", "toBus", "circuitId", "pFrom", "qFrom", "pTo", "qTo",
        "pLoss", "qLoss", "mvaFrom", "mvaTo", "rateA", "loadingPercent",
    }


# Parallel linear algebra reassociates, so values move ~1e-14; only row
# identity and ordering are exact.
_RANK_INVARIANT_TOL = 1e-9


@pytest.mark.integration
@pytest.mark.mpi
def test_gathered_tables_rank_invariant(tests_data_dir, require_mpiexec):
    """A correct gather loses and duplicates nothing across rank counts."""
    import json

    body = _TABLE_DUMP.format(xml="input_14.xml")
    serial = run_inline(body, cwd=tests_data_dir)
    par = run_inline(body, cwd=tests_data_dir, mpi_np=2)
    assert serial.returncode == 0, serial.stderr
    assert par.returncode == 0, par.stderr

    assert _extract(serial.stdout, "COUNTS=") == _extract(par.stdout, "COUNTS=")
    for key in ("BUSES=", "BRANCHES=", "GENS="):
        a = json.loads(_extract(serial.stdout, key))
        b = json.loads(_extract(par.stdout, key))
        assert len(a) == len(b), f"{key} row count differs"
        for i, (x, y) in enumerate(zip(a, b)):
            assert set(x) == set(y), f"{key} row {i} column set differs"
            for k in x:
                if isinstance(x[k], float):
                    assert abs(x[k] - y[k]) < _RANK_INVARIANT_TOL, (
                        f"{key} row {i} field {k}: {x[k]} vs {y[k]}"
                    )
                else:
                    # IDs, ordering and circuit tags must match exactly.
                    assert x[k] == y[k], (
                        f"{key} row {i} field {k}: {x[k]!r} vs {y[k]!r}"
                    )


def _extract(text: str, prefix: str) -> str:
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(prefix):
            return line[len(prefix):]
    raise AssertionError(f"'{prefix}' not found in output:\n{text}")


# -------------------------------------------------------------
# Violations
# -------------------------------------------------------------


@pytest.mark.integration
def test_violations_agrees_with_cpp_voltage_check(tests_data_dir):
    """Agree with checkVoltageViolations(); its bool is the only oracle."""
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "input_14.xml", suppress_output=True)
            result = pf.solve()
            # Deliberately not bound to a local: a surviving reference to
            # the pybind11 app outlives the wrapper and aborts at MPI
            # finalize (MPI_Iprobe on MPI_COMM_NULL).
            for lo, hi in [(0.9, 1.1), (1.02, 1.06), (1.0, 1.2), (1.05, 1.1)]:
                pf._pfapp.setVoltageLimits(lo, hi)
                cpp_ok = pf._pfapp.checkVoltageViolations()  # True == none
                pf._pfapp.clearVoltageViolations()
                py = result.violations(min_voltage=lo, max_voltage=hi)["voltage"]
                print(f"AGREE={cpp_ok == (len(py) == 0)} "
                      f"band={lo},{hi} n={len(py)}")
        """,
        cwd=tests_data_dir,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    agrees = [ln for ln in r.stdout.splitlines() if ln.strip().startswith("AGREE=")]
    assert len(agrees) == 4, f"expected 4 bands:\n{r.stdout}"
    assert all("AGREE=True" in ln for ln in agrees), f"disagreement:\n{r.stdout}"
    # A band that flags nothing would make the agreement vacuous.
    assert any("n=6" in ln for ln in agrees), f"no band found violations:\n{r.stdout}"


@pytest.mark.integration
def test_violations_reports_unrated_branches(tests_data_dir):
    """IEEE14.raw has no ratings, which must not read as "no overloads"."""
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "input_14.xml", suppress_output=True)
            v = pf.solve().violations()
            print(f"N_BRANCHES={v['n_branches']}")
            print(f"UNRATED={v['unrated_branches']}")
            print(f"OVERLOAD={len(v['overload'])}")
        """,
        cwd=tests_data_dir,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "N_BRANCHES=20" in r.stdout
    assert "UNRATED=20" in r.stdout
    assert "OVERLOAD=0" in r.stdout


@pytest.mark.integration
def test_violations_detects_overload(tests_data_dir, tmp_path, rated_raw):
    """Halved ratings put several branches over 100%; the C++ check agrees."""
    d = _rated_case(tests_data_dir, tmp_path, rated_raw, scale=0.5)
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "case.xml", suppress_output=True)
            result = pf.solve()
            v = result.violations()
            print(f"UNRATED={v['unrated_branches']}")
            print(f"OVERLOAD={len(v['overload'])}")
            print(f"WORST={max(o['loadingPercent'] for o in v['overload']):.1f}")
            print(f"AGREE={pf._pfapp.checkLineOverloadViolations() is False}")
        """,
        cwd=d,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "UNRATED=0" in r.stdout
    assert "AGREE=True" in r.stdout
    n = int(_extract(r.stdout, "OVERLOAD="))
    assert n >= 3, f"expected several overloads, got {n}:\n{r.stdout}"
    assert float(_extract(r.stdout, "WORST=")) > 150.0


@pytest.mark.integration
def test_violations_threshold_and_unrated_on_rated_case(
    tests_data_dir, tmp_path, rated_raw
):
    """At rating, nothing is overloaded; at 80% several branches are."""
    d = _rated_case(tests_data_dir, tmp_path, rated_raw)
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "case.xml", suppress_output=True)
            result = pf.solve()
            print(f"UNRATED={result.violations()['unrated_branches']}")
            print(f"AT100={len(result.violations()['overload'])}")
            v80 = result.violations(overload_threshold=80.0)
            print(f"AT80={len(v80['overload'])}")
        """,
        cwd=d,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "UNRATED=0" in r.stdout
    assert "AT100=0" in r.stdout
    assert int(_extract(r.stdout, "AT80=")) >= 3


# -------------------------------------------------------------
# Bulk export
# -------------------------------------------------------------


@pytest.mark.integration
def test_to_csv_writes_every_table(tests_data_dir, tmp_path):
    """Each table exports with its full header; the legacy view still works."""
    r = run_inline(
        f"""
        from gridpack import Session, PowerFlow
        out = {str(tmp_path)!r}
        with Session() as s:
            pf = PowerFlow(s, "input_14.xml", suppress_output=True)
            result = pf.solve()
            for t in ("buses", "branches", "generators"):
                result.to_csv(f"{{out}}/{{t}}.csv", table=t)
            result.to_csv(f"{{out}}/legacy.csv", [1, 2, 3])
            print("WROTE=ok")
        """,
        cwd=tests_data_dir,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "WROTE=ok" in r.stdout

    header = (tmp_path / "buses.csv").read_text().splitlines()
    assert header[0].startswith("busId,name,type,area,zone,baseKV,voltage")
    assert len(header) == 15                       # 14 buses + header
    assert len((tmp_path / "branches.csv").read_text().splitlines()) == 21
    assert (tmp_path / "generators.csv").read_text().splitlines()[0].startswith(
        "busId,genId,pGen,qGen"
    )
    # The narrow per-bus view is unchanged.
    legacy = (tmp_path / "legacy.csv").read_text().splitlines()
    assert legacy[0] == "bus,vmag,vangle"
    assert len(legacy) == 4


@pytest.mark.integration
def test_to_records_rejects_unknown_table(tests_data_dir):
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as s:
            pf = PowerFlow(s, "input_14.xml", suppress_output=True)
            result = pf.solve()
            try:
                result.to_records(table="nope")
            except ValueError as e:
                print(f"RAISED={'nope' in str(e)}")
        """,
        cwd=tests_data_dir,
    )
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    assert "RAISED=True" in r.stdout


# -------------------------------------------------------------
# Bus data-collection parameters
# -------------------------------------------------------------
# modifyDataCollectionBusParam writes the *unindexed* key while the solver
# reads BUS_SHUNT_BL:0, so a shunt edit round-trips through the API and
# never changes the answer.  These pin the guard and the working path.

_PER_SHUNT = ("BUS_SHUNT_GL", "BUS_SHUNT_BL", "SHUNT_STATUS")


@pytest.mark.integration
@pytest.mark.parametrize("key", _PER_SHUNT)
def test_bus_param_rejects_per_shunt_keys(tests_data_dir, key):
    """A silent no-op is worse than an error, so both directions must raise."""
    r = run_inline(f"""
        import gridpack
        s = gridpack.Session()
        pf = gridpack.PowerFlow(s, "input_14.xml", suppress_output=True)
        for op in ("get", "set"):
            try:
                if op == "get":
                    pf.get_bus_param(9, "{key}")
                else:
                    pf.set_bus_param(9, "{key}", 1.0)
                print("NORAISE", op)
            except ValueError as e:
                assert "unindexed" in str(e), e
                print("RAISED", op)
        s.close()
    """, cwd=tests_data_dir)
    assert r.returncode == 0, r.stderr[-2000:]
    assert r.stdout.count("RAISED") == 2, r.stdout
    assert "NORAISE" not in r.stdout


@pytest.mark.integration
def test_bus_param_write_reaches_the_solver(tests_data_dir):
    """set + reload + solve must move the answer, or the write was inert.

    Bus 2 is PV, so its voltage is pinned at 1.045 until it becomes PQ.
    """
    r = run_inline("""
        import gridpack
        s = gridpack.Session()
        pf = gridpack.PowerFlow(s, "input_14.xml", suppress_output=True)
        before = pf.solve().get_bus_solution(2)[0]
        assert pf.get_bus_param(2, "BUS_TYPE") == 2
        assert pf.set_bus_param(2, "BUS_TYPE", 1)
        pf.reload()
        after = pf.solve().get_bus_solution(2)[0]
        print("BEFORE %.8f AFTER %.8f" % (before, after))
        s.close()
    """, cwd=tests_data_dir)
    assert r.returncode == 0, r.stderr[-2000:]
    before, after = (float(x) for x in re.search(
        r"BEFORE (\S+) AFTER (\S+)", r.stdout).groups())
    assert before == pytest.approx(1.045, abs=1e-9), before
    assert abs(after - before) > 1e-6, "BUS_TYPE edit never reached the solver"


@pytest.mark.integration
def test_bus_param_reports_failed_writes(tests_data_dir):
    """False, not a silent success, for the ways a write can miss."""
    r = run_inline("""
        import gridpack
        s = gridpack.Session()
        pf = gridpack.PowerFlow(s, "input_14.xml", suppress_output=True)
        # Index-keyed, no unindexed twin: absent rather than misleading.
        print("LOAD_PL", pf.get_bus_param(9, "LOAD_PL"),
              pf.set_bus_param(9, "LOAD_PL", 1.0))
        print("UNKNOWN_KEY", pf.get_bus_param(9, "NO_SUCH_KEY"),
              pf.set_bus_param(9, "NO_SUCH_KEY", 1.0))
        print("UNKNOWN_BUS", pf.set_bus_param(99999, "BUS_BASEKV", 1.0))
        # int and float are separate maps; neither is coerced.
        print("INT_INTO_DOUBLE", pf.set_bus_param(9, "BUS_BASEKV", 138))
        print("FLOAT_INTO_INT", pf.set_bus_param(9, "BUS_TYPE", 2.0))
        for bad in ("138", True):
            try:
                pf.set_bus_param(9, "BUS_BASEKV", bad)
                print("NORAISE", type(bad).__name__)
            except TypeError:
                print("TYPEERROR", type(bad).__name__)
        s.close()
    """, cwd=tests_data_dir)
    assert r.returncode == 0, r.stderr[-2000:]
    assert "LOAD_PL None False" in r.stdout
    assert "UNKNOWN_KEY None False" in r.stdout
    assert "UNKNOWN_BUS False" in r.stdout
    assert "INT_INTO_DOUBLE False" in r.stdout
    assert "FLOAT_INTO_INT False" in r.stdout
    assert "TYPEERROR str" in r.stdout and "TYPEERROR bool" in r.stdout
    assert "NORAISE" not in r.stdout




# Generator, load and branch edits are judged by the solved line flow on
# 1-2, not by the reports: generators() shows the slack's scheduled output
# and buses() the original load, whatever the solve used.
_ELEMENT_EDIT = """
    import gridpack
    s = gridpack.Session()
    pf = gridpack.PowerFlow(s, "input_14.xml", suppress_output=True)
    flow = lambda r: {(b["fromBus"], b["toBus"]): b["pFrom"]
                      for b in r.branches()}
    before = flow(pf.solve())
    print("OLD %r" % (pf.get_KIND_param(WHERE, "NAME"),))
    print("SET %r" % (pf.set_KIND_param(WHERE, "NAME", VALUE),))
    print("NEW %r" % (pf.get_KIND_param(WHERE, "NAME"),))
    pf.reload()
    after = flow(pf.solve(strict=False))
    print("FLOW12 %.4f %.4f" % (before[(1, 2)], after[(1, 2)]))
    print("HAS23 %s" % ((2, 3) in after))
    s.close()
"""


@pytest.mark.integration
@pytest.mark.parametrize("kind,where,name,old,value", [
    ("gen", '2, "1"', "GENERATOR_PG", 40.0, 60.0),
    ("load", '9, "1"', "LOAD_PL", 29.5, 60.0),
    ("branch", '2, 3, "BL"', "BRANCH_STATUS", 1, 0),
])
def test_element_param_write_reaches_the_solver(tests_data_dir, kind, where,
                                                name, old, value):
    body = (_ELEMENT_EDIT.replace("KIND", kind).replace("WHERE", where)
            .replace("NAME", name).replace("VALUE", repr(value)))
    r = run_inline(body, cwd=tests_data_dir)
    assert r.returncode == 0, r.stderr[-2000:]
    assert "OLD %r" % old in r.stdout and "SET True" in r.stdout
    assert "NEW %r" % value in r.stdout
    before, after = (float(x) for x in re.search(
        r"FLOW12 (\S+) (\S+)", r.stdout).groups())
    assert abs(after - before) > 1.0, "%s edit never reached the solver" % kind
    # Switching 2-3 out is the one edit that removes a branch.
    assert ("HAS23 False" in r.stdout) == (kind == "branch")


@pytest.mark.integration
def test_element_param_reports_failed_writes(tests_data_dir):
    r = run_inline("""
        import gridpack
        s = gridpack.Session()
        pf = gridpack.PowerFlow(s, "input_14.xml", suppress_output=True)
        print("BAD_GEN_ID", pf.set_gen_param(2, "9", "GENERATOR_PG", 1.0))
        print("BAD_LOAD_ID", pf.set_load_param(9, "9", "LOAD_PL", 1.0))
        print("BAD_CKT", pf.set_branch_param(2, 3, "ZZ", "BRANCH_STATUS", 0))
        print("INT_INTO_DOUBLE", pf.set_gen_param(2, "1", "GENERATOR_PG", 50))
        print("PFAPP", pf.pfapp is pf._pfapp)
        try:
            pf.set_branch_param(2, 3, "BL", "BRANCH_STATUS", True)
            print("NORAISE")
        except TypeError:
            print("TYPEERROR")
        s.close()
    """, cwd=tests_data_dir)
    assert r.returncode == 0, r.stderr[-2000:]
    for line in ("BAD_GEN_ID False", "BAD_LOAD_ID False", "BAD_CKT False",
                 "INT_INTO_DOUBLE False", "PFAPP True", "TYPEERROR"):
        assert line in r.stdout, r.stdout
# -------------------------------------------------------------
# Bus names
# -------------------------------------------------------------
# The name is in the parser's DataCollection, not in BusResult, so it is
# captured at readNetwork and joined onto the rows by bus number.  The
# join has to happen BEFORE the allgather: the capture is rank-local, so
# no rank holds names for another rank's buses.


def _named_result(bus_ids, names, comm=None):
    """A PowerFlowResult over stub records, with no solver behind it."""
    from types import SimpleNamespace
    from gridpack import PowerFlowResult
    from gridpack.results import _BUS_FIELDS

    recs = [SimpleNamespace(**{f: (b if f == "busId" else 0.0)
                               for f in _BUS_FIELDS})
            for b in bus_ids]
    app = SimpleNamespace(collectResults=lambda: SimpleNamespace(
        buses=recs, branches=[], generators=[]))
    return PowerFlowResult(app, nonlinear=True, bus_names=names,
                           mpi_comm=comm)


def test_bus_name_follows_busid_in_every_row():
    rows = _named_result([2, 1], {1: "BUS-1", 2: "BUS-2"}).buses()
    assert list(rows[0])[:2] == ["busId", "name"]
    assert [(r["busId"], r["name"]) for r in rows] == [(1, "BUS-1"),
                                                      (2, "BUS-2")]


def test_bus_name_is_empty_when_the_parser_had_none():
    rows = _named_result([1], {}).buses()
    assert rows[0]["name"] == ""


def test_bus_names_join_before_the_gather():
    """This rank holds no name for bus 9, so a late join would blank it."""
    class Comm:
        def Get_size(self):
            return 2

        def allgather(self, rows):
            return [rows, [{"busId": 9, "name": "BUS-9", "voltage": 1.0}]]

    r = _named_result([1], {1: "BUS-1"}, comm=Comm())
    assert {row["busId"]: row["name"] for row in r.buses()} == {
        1: "BUS-1", 9: "BUS-9"}


@pytest.mark.parametrize(
    "raw,expected",
    [
        # PTI23 stores the field verbatim, quotes and column padding
        # included; the v33+ parsers hand it back already clean.
        ("'BUS-1       '", "BUS-1"),
        ("'Riversid'", "Riversid"),
        ("  'BUS-1  '  ", "BUS-1"),
        ("BUS-1", "BUS-1"),
        ("", ""),
        (None, ""),
    ],
)
def test_bus_name_drops_psse_quotes_and_padding(raw, expected):
    from gridpack.powerflow import _clean_bus_name
    assert _clean_bus_name(raw) == expected


_NAME_DUMP = """
    import json
    from gridpack import Session, PowerFlow
    with Session() as s:
        pf = PowerFlow(s, "{xml}", suppress_output=True)
        buses = pf.solve().buses()
        if s.rank == 0:
            print("NAMES=" + json.dumps({{b["busId"]: b["name"]
                                          for b in buses}}))
"""


@pytest.mark.integration
def test_bus_names_reach_the_rows_from_a_v23_network(tests_data_dir):
    import json
    r = run_inline(_NAME_DUMP.format(xml="input_14.xml"), cwd=tests_data_dir)
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    names = json.loads(_extract(r.stdout, "NAMES="))
    assert names["1"] == "BUS-1"
    assert all(names[str(b)] == "BUS-%d" % b for b in range(1, 15)), names


@pytest.mark.integration
def test_bus_names_reach_the_rows_from_a_v33_network(
    tests_data_dir, tmp_path, rated_raw
):
    """A different parser fills BUS_NAME, so v33 needs its own check."""
    import json
    case = _rated_case(tests_data_dir, tmp_path, rated_raw)
    r = run_inline(_NAME_DUMP.format(xml="case.xml"), cwd=case)
    assert r.returncode == 0, f"stdout:\n{r.stdout}\nstderr:\n{r.stderr}"
    names = json.loads(_extract(r.stdout, "NAMES="))
    assert all(names[str(b)] == "BUS-%d" % b for b in range(1, 15)), names


def test_voltage_violation_rows_carry_the_bus_name():
    """Bus 9 says little on its own; the name is what a report needs."""
    v = _named_result([9], {9: "Riversid"}).violations()["voltage"]
    assert [(r["busId"], r["name"]) for r in v] == [(9, "Riversid")]


# The slack's output is checked against the flows leaving bus 1 (no load
# or shunt there), not against either GridPACK getter: collectResults
# reported its scheduled P and Q, which the solve never updates.
_SLACK = """
    import gridpack
    s = gridpack.Session()
    pf = gridpack.PowerFlow(s, "input_14.xml", suppress_output=True)
    r = pf.solve()
    if EDIT:
        pf.set_gen_param(2, "1", "GENERATOR_PG", 60.0)
        pf.set_load_param(9, "1", "LOAD_PL", 60.0)
        pf.set_load_param(9, "1", "LOAD_QL", 40.0)
        pf.reload()
        r = pf.solve()
    out = [b for b in r.branches() if 1 in (b["fromBus"], b["toBus"])]
    gen = [g for g in r.generators() if g["busId"] == 1][0]
    bus = [b for b in r.buses() if b["busId"] == 1][0]
    if s.rank == s.size - 1:          # at np=2, a rank the writer skips
        print("FLOW %r %r" % (
            sum(b["pFrom"] if b["fromBus"] == 1 else b["pTo"] for b in out),
            sum(b["qFrom"] if b["fromBus"] == 1 else b["qTo"] for b in out)))
        print("GEN %r %r" % (gen["pGen"], gen["qGen"]))
        print("BUS %r %r %r %r" % (bus["pGen"], bus["qGen"],
                                   bus["pInjection"], bus["qInjection"]))
    s.close()
"""


def _slack_values(stdout):
    vals = {}
    for line in stdout.splitlines():
        if line.split()[:1] and line.split()[0] in ("FLOW", "GEN", "BUS"):
            vals[line.split()[0]] = [float(x) for x in line.split()[1:]]
    return vals


def _assert_slack_is_solved(vals):
    (p, q), (gp, gq), (bp, bq, bpi, bqi) = vals["FLOW"], vals["GEN"], vals["BUS"]
    for got in (gp, bp, bpi):          # bus 1 has no load: injection == gen
        assert got == pytest.approx(p, abs=1e-3)
    for got in (gq, bq, bqi):
        assert got == pytest.approx(q, abs=1e-3)


@pytest.mark.integration
@pytest.mark.parametrize("edit", [False, True])
def test_slack_output_is_the_solved_one(tests_data_dir, edit):
    """Stock case: Q solves at -16.549 against -16.9 scheduled.  Edited:
    +20 MW on gen 2 and +30.5 MW on load 9 move the slack to ~245.9 MW."""
    r = run_inline(_SLACK.replace("EDIT", str(edit)), cwd=tests_data_dir)
    assert r.returncode == 0, r.stderr[-2000:]
    vals = _slack_values(r.stdout)
    _assert_slack_is_solved(vals)
    if edit:
        assert vals["GEN"][0] > 240.0, vals


@pytest.mark.integration
@pytest.mark.mpi
def test_slack_output_is_the_solved_one_on_two_ranks(tests_data_dir,
                                                     require_mpiexec):
    """The writer's rows reach rank 0 only; rank 1 must see them too."""
    r = run_inline(_SLACK.replace("EDIT", "True"), cwd=tests_data_dir,
                   mpi_np=2, timeout=180)
    assert r.returncode == 0, r.stderr[-2000:]
    _assert_slack_is_solved(_slack_values(r.stdout))


# three buses; bus 3 regulates bus 2 through a 0.05 pu reactance
_CYCLE_RAW = """0,    100.00, 33, 0, 0, 60.00
Synthetic remote control cycle with reversed voltage sensitivity
Bus 3 regulates bus 2 through a 0.05 pu reactance.
1,'BUS-1       ',100.0000,3,1,2,1,1.0,0.0
2,'BUS-2       ',100.0000,1,1,2,1,1.0,0.0
3,'BUS-3       ',100.0000,2,1,2,1,1.0,0.0
0 / END OF BUS DATA, BEGIN LOAD DATA
0 / END OF LOAD DATA, BEGIN FIXED SHUNT DATA
0 / END OF FIXED SHUNT DATA, BEGIN GENERATOR DATA
1,'1 ',0,0,100,-100,1,0,100.000,0.00000,1.00000,0.00000,0.00000,1.00000,1,100.0,100,-100,1,1.0000,0,1.0000,0,1.0000,0,1.0000,0,1.0000
3,'1 ',0,0,1,-1,1.01,2,100.000,0.00000,1.00000,0.00000,0.00000,1.00000,1,100.0,100,-100,1,1.0000,0,1.0000,0,1.0000,0,1.0000,0,1.0000
0 / END OF GENERATOR DATA, BEGIN BRANCH DATA
1,2,'BL',0,-0.1,0,0.00,0.00,0.00,0.00000,0.00000,0.00000,0.00000,1,1,0.0,1,1.0000,0,1.0000,0,1.0000,0,1.0000
2,3,'BL',0,0.05,0,0.00,0.00,0.00,0.00000,0.00000,0.00000,0.00000,1,1,0.0,1,1.0000,0,1.0000,0,1.0000,0,1.0000
0 / END OF BRANCH DATA, BEGIN TRANSFORMER DATA
0 / END OF TRANSFORMER DATA, BEGIN AREA DATA
   1,    0,     0.000,     3.000,'            '
0 / END OF AREA DATA, BEGIN TWO-TERMINAL DC DATA
0 / END OF TWO-TERMINAL DC DATA, BEGIN VOLTAGE SOURCE CONVERTER DATA
0 / END OF VOLTAGE SOURCE CONVERTER DATA, BEGIN IMPEDANCE CORRECTION DATA
0 / END OF IMPEDANCE CORRECTION DATA, BEGIN MULTI-TERMINAL DC DATA
0 / END OF MULTI-TERMINAL DC DATA, BEGIN MULTI-SECTION LINE DATA
0 / END OF MULTI-SECTION LINE DATA, BEGIN ZONE DATA
   2,'ZONE_2  '
0 / END OF ZONE DATA, BEGIN INTER-AREA TRANSFER DATA
0 / END OF INTER-AREA TRANSFER DATA, BEGIN OWNER DATA
    1,'1'
0 / END OF OWNER DATA, BEGIN FACTS CONTROL DEVICE DATA
0 / END OF FACTS CONTROL DEVICE DATA, BEGIN SWITCHED SHUNT DATA
0 /END OF SWITCHED SHUNT DATA, BEGIN GNE DEVICE DATA
0 /END OF GNE DEVICE DATA
Q
"""

_CYCLE_XML = """<?xml version="1.0" encoding="utf-8"?>
<Configuration>
  <Powerflow>
    <networkConfiguration>remote_reg_cycle.raw</networkConfiguration>
    <maxIteration>50</maxIteration>
    <tolerance>1.0e-6</tolerance>
    <qlim>true</qlim>
    <LinearSolver>
      <PETScOptions>
        -ksp_type richardson
        -pc_type lu
        -pc_factor_mat_solver_type superlu_dist
        -ksp_max_it 1
      </PETScOptions>
    </LinearSolver>
  </Powerflow>
</Configuration>
"""


@pytest.mark.integration
def test_remote_regulation_cycle(tmp_path):
    """The last Newton iteration succeeds but remote Q control fails."""
    (tmp_path / "remote_reg_cycle.raw").write_text(_CYCLE_RAW)
    (tmp_path / "input_remote_reg_cycle.xml").write_text(_CYCLE_XML)
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as session:
            pf = PowerFlow(session, "input_remote_reg_cycle.xml")
            result = pf.solve(strict=False)
            assert result.convergence.finalTolerance <= 1e-6
            assert result._solver_converged is False
            assert result.convergence.converged is False
            assert result.converged is False
        """,
        cwd=tmp_path,
    )
    assert r.returncode == 0, r.stdout + r.stderr
    assert "remote regulation: no state within" in r.stdout


@pytest.mark.integration
def test_remote_regulation_iteration_limit(tmp_path):
    """A pending Q adjustment needs another solve."""
    import xml.etree.ElementTree as ET
    from .conftest import _data_sets, _stage

    data = _data_sets()
    _stage(tmp_path, data / "raw/IEEE14_remote_reg.raw")
    config = ET.parse(data / "input/powerflow/input_14_remote_reg.xml")
    section = config.find("Powerflow")
    ET.SubElement(section, "qlimDeadband").text = "1e-6"
    config.write(tmp_path / "input.xml")
    r = run_inline(
        """
        from gridpack import Session, PowerFlow
        with Session() as session:
            result = PowerFlow(session, "input.xml").solve(strict=False)
            assert result.convergence.finalTolerance <= 1e-6
            assert not result.convergence.converged
            assert not result.converged
        """,
        cwd=tmp_path,
    )
    assert r.returncode == 0, r.stdout + r.stderr
    assert "Controller iteration limit" in r.stdout
