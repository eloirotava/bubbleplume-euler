import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import make_case


def test_case_files_are_written(tmp_path):
    case = tmp_path / "c"
    make_case.gera(str(case), mdot=10.0, H=50.0)
    for f in ("system/controlDict", "system/blockMeshDict", "constant/phaseProperties"):
        assert (case / f).is_file(), f
