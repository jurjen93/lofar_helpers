import re
from functools import lru_cache
from importlib import metadata
from pathlib import Path

__author__ = "Jurjen de Jong"

PYPROJECT = Path(__file__).resolve().parents[2] / 'pyproject.toml'


@lru_cache(maxsize=None)
def lofar_helpers_info():
    """
    Version and author of lofar_helpers, from pyproject.toml when run from the repository,
    otherwise from the installed package metadata

    :return: (version, author)
    """

    if PYPROJECT.is_file():
        text = PYPROJECT.read_text()
        version = re.search(r'^version\s*=\s*"([^"]+)"', text, re.M)
        author = re.search(r'^authors\s*=\s*\[\s*\{\s*name\s*=\s*"([^"]+)"', text, re.M)
        if version and author:
            return version.group(1), author.group(1)

    try:
        meta = metadata.metadata('lofar_helpers')
        return meta['Version'], meta.get('Author') or 'unknown'
    except metadata.PackageNotFoundError:
        return 'unknown', 'unknown'


def history_line(tool):
    """
    FITS HISTORY text for a lofar_helpers tool

    :param tool: name of the tool
    :return: history text
    """

    version, author = lofar_helpers_info()
    return f'lofar_helpers {version}: {tool} (author: {author})'


def add_history(header, tool):
    """
    Add a HISTORY card about the lofar_helpers tool to a FITS header (in place)

    :param header: astropy fits header
    :param tool: name of the tool
    """

    header.add_history(history_line(tool))
