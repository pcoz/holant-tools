"""The example scripts for the calls added in 0.8.0, and for the sum along
the short side added after it, run and print the figures their pages give."""

import os
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def run(folder, script):
    path = os.path.join(ROOT, "examples", folder, script)
    env = dict(os.environ, PYTHONPATH=ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""))
    done = subprocess.run([sys.executable, path], capture_output=True, text=True, env=env, timeout=600)
    assert done.returncode == 0, done.stderr
    return done.stdout


def test_example_21_pair_networks():
    pytest.importorskip("numpy")
    out = run("21-pair-networks", "pair_network_example.py")
    assert "274397058" in out
    assert "162217322237952/244140625" in out
    assert "43666981/39603838437" in out


def test_example_22_weighted_matchings():
    out = run("22-weighted-matchings", "weighted_matchings.py")
    assert "kasteleyn_orient + holant_planar: 281" in out
    assert "18806761/4096" in out
    assert "4096/18806761" in out
    assert "together: 108" in out
    assert "it needs 1 handle" in out


def test_example_23_surfaces_one_matrix_at_a_time():
    out = run("23-surfaces-one-matrix-at-a-time", "surfaces_one_matrix_at_a_time.py")
    assert "one matrix at a time:       272" in out
    assert "29857/16" in out
    assert "311853312 tilings" in out
    assert "4161957566985310208 tilings" in out


def test_example_24_sum_along_the_short_side():
    pytest.importorskip("numpy")
    out = run("24-sum-along-the-short-side", "short_side_example.py")
    assert "matching route: at a cost, 16 Pfaffians" in out
    assert "carries 4 sites at once, visits 190 table entries" in out
    assert "333132009652224/1220703125" in out
    assert "five or more down: 654421151/169439702175" in out
    assert out.count("162217322237952/244140625") == 2
    assert "59698365864083456/1220703125" in out
    assert "a fraction of 1396 digits over 5^1200" in out
    assert "  16              17                15320862" in out
    assert "would carry 31 places at once" in out
    assert "2^31 = 2147483648 entries" in out
