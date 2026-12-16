"""Settings of omnipath-resources.

Configuration files are read from the working directory and from the user
config directory (``omnipath_resources.yaml`` or ``settings.yaml``). The old
omnipath-resources locations (``~/.pypath``, ``~/.config/pypath``, ``~/.cache/pypath``)
and the ``PYPATH_*`` environment variables are not read.
"""

import logging
import os

from pypath_common import session

__all__ = ['ENV', 'get', 'settings', 'setup']

#: The environment variables of omnipath-resources: setting -> variable.
ENV = {
    'data_dir': 'OMNIPATH_RESOURCES_DATA_DIR',
    'table_tmpdir': 'OMNIPATH_RESOURCES_TABLE_TMPDIR',
    'table_threads': 'OMNIPATH_RESOURCES_TABLE_THREADS',
    'table_memory': 'OMNIPATH_RESOURCES_TABLE_MEMORY',
    'connect_timeout': 'OMNIPATH_RESOURCES_CONNECT_TIMEOUT',
    'read_timeout': 'OMNIPATH_RESOURCES_READ_TIMEOUT',
}

_RENAMED = {
    'PYPATH_DOWNLOAD_DATADIR': ENV['data_dir'],
    'PYPATH_TABLE_TMPDIR': ENV['table_tmpdir'],
    'PYPATH_TABLE_THREADS': ENV['table_threads'],
    'PYPATH_TABLE_MEMORY': ENV['table_memory'],
    'PYPATH_CONNECT_TIMEOUT': ENV['connect_timeout'],
    'PYPATH_READ_TIMEOUT': ENV['read_timeout'],
    'PYPATH_LOG': 'OMNIPATH_RESOURCES_LOG',
}


def _check_old_environment() -> None:
    """Stop if the download folder is set only with its old pypath name.

    A silent fallback to the default folder would download every resource
    again. The other old variables only cause a warning.
    """

    if (
        'PYPATH_DOWNLOAD_DATADIR' in os.environ and
        ENV['data_dir'] not in os.environ
    ):
        msg = (
            'PYPATH_DOWNLOAD_DATADIR is not read any more: '
            f'set {ENV["data_dir"]} instead.'
        )
        raise RuntimeError(msg)

    old = sorted(
        name for name in os.environ
        if name.startswith('PYPATH_') and name != 'PYPATH_DOWNLOAD_DATADIR'
    )

    if old:
        logging.getLogger(__name__).warning(
            'Ignored environment variables: %s. The new names: %s.',
            ', '.join(old),
            ', '.join(_RENAMED.get(name, '(none)') for name in old),
        )


_check_old_environment()

settings = session('omnipath_resources').config
get = settings.get
setup = settings.setup
