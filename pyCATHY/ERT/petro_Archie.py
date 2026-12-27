"""Former name of :mod:`pyCATHY.ERT.archie`, kept so that existing scripts still run."""
import sys

from pyCATHY.ERT import archie

sys.modules[__name__] = archie  # the same module under both names
