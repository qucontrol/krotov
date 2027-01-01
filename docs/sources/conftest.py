"""This file is automatically executed by pytest when testing anything in the
docs folder"""

import pytest

import krotov

collect_ignore = ['conf.py', 'apidoc_renderer.py']


@pytest.fixture(autouse=True)
def set_doctest_env(doctest_namespace):
    """Inject the package itself into the doctest namespace."""
    doctest_namespace['krotov'] = krotov


def pytest_collectstart(collector):
    """Ignore stderr and widget output when verifying notebooks.

    See https://nbval.readthedocs.io/en/latest/#Skipping-certain-output-types
    """
    if collector.__class__.__name__ == 'IPyNbFile':
        collector.skip_compare += (
            'application/javascript',
            'stderr',
            'application/vnd.jupyter.widget-view+json',
        )
