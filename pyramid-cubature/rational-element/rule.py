"""Six points for the five-node rational pyramid. Standard library only."""

from math import sqrt


def six_points():
    """Return Cartesian (x,y,z,volume weight), with base [-1,1]^2 at z=0."""
    radial = sqrt(3 / 5)
    a, b = sqrt(2 / 3), sqrt(2 / 9)
    points = [
        (radial * u, radial * v, 1 - radial, 1 / 4)
        for u, v in [(a, b), (-b, a), (-a, -b), (b, -a)]
    ]
    mean = 3 * (1 - radial)
    low = 1 / 10
    high = (3 / 5 - low * mean) / (mean - low)
    high_fraction = (mean - low) / (high - low)
    points.extend(
        [
            (0.0, 0.0, 1 - low, (1 - high_fraction) / 3),
            (0.0, 0.0, 1 - high, high_fraction / 3),
        ]
    )
    return points


if __name__ == "__main__":
    print("x,y,z,weight")
    for row in six_points():
        print(",".join(format(v, ".17g") for v in row))
