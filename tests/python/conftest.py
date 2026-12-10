"""Import the bin/ scripts as modules (they have no .py package and guard main())."""
import importlib.util
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[2] / 'bin'


def load(name):
    spec = importlib.util.spec_from_file_location(name, BIN / f'{name}.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope='session')
def meta():
    return load('do_meta_statistical_tests')


@pytest.fixture(scope='session')
def munge():
    return load('munge_sumstats_for_exwas_meta')


@pytest.fixture(scope='session')
def merge():
    return load('merge_group_files')


@pytest.fixture(scope='session')
def tables():
    return load('make_summary_tables')
