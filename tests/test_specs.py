import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import ldo

def test_output_and_stability():
    for i in (0.1e-3, 1e-3, 10e-3):
        p = dict(ldo.BASE, iload=i)
        assert abs(ldo.solve(p)[ldo.I['out']] - 1.5) < 0.015
        assert ldo.loop(p)[5] >= 45

def test_load_step():
    _, _, y = ldo.load_step(ldo.BASE)
    assert y[0] - y.min() < 0.1
