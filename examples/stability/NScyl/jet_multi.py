"""Ring of circular jets, one centered at r=1 in each periodic sector."""
from pathlib import Path
import sys
import numpy as np

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from examples.stability.NScyl.jet_sector_common import parser, run


def multi_velocity(r, theta, n, delta, rjet):
    """Sum jets of unit amplitude centered on the unit circle."""
    velocity = np.zeros(np.broadcast_shapes(np.shape(r), np.shape(theta)))
    for j in range(n):
        angle = (j + 0.5) * 2 * np.pi / n
        distance = np.sqrt(np.maximum(0.0, r*r + 1.0 - 2*r*np.cos(theta-angle)))
        velocity += 0.5 * (1.0 - np.tanh((distance-rjet) / delta))
    return velocity


def main(argv=None):
    p = parser(__doc__)
    p.add_argument('--rjet', type=float, default=0.25, help='radius of each jet')
    args = p.parse_args(argv)
    if args.rjet <= 0:
        p.error('rjet must be positive')
    return run(args, p, lambda r, theta: multi_velocity(
        r, theta, args.n, args.delta, args.rjet), ux_inner_bc='dirichlet')

if __name__ == '__main__':
    main()
