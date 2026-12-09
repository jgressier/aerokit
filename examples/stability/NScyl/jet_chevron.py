"""Chevron jet with sinusoidal shear-layer radius on a periodic sector."""
from pathlib import Path
import sys
import numpy as np

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from examples.stability.NScyl.jet_sector_common import parser, run


def chevron_velocity(r, theta, n, delta, deltar):
    """Tanh jet with sinusoidal shear midpoint about r=1."""
    radius = 1.0 + deltar * np.cos(n * theta)
    return 0.5 * (1.0 - np.tanh((r - radius) / delta))


def main(argv=None):
    p = parser(__doc__)
    p.add_argument('--deltar', type=float, default=0.1,
                   help='amplitude of the shear-layer radius variation')
    args = p.parse_args(argv)
    if not 0 <= args.deltar < 1:
        p.error('deltar must satisfy 0 <= deltar < 1')
    return run(args, p, lambda r, theta: chevron_velocity(
        r, theta, args.n, args.delta, args.deltar), ux_inner_bc='neumann')

if __name__ == '__main__':
    main()
