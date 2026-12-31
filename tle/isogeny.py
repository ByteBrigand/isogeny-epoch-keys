"""Two-isogenies by Velu's formulas, and the public walk built from them.

A step is determined by its kernel generator, a point of order two. The walk is
public: `walk_step` derives which of the available kernels to take from a label
and the step index, and refuses the one that would go back where it came from.
"""

import hashlib
from typing import List, NamedTuple, Optional, Tuple

from tle import curve as C
from tle import field as F
from tle.curve import Curve, MaybePoint, Point
from tle.field import Fp2


class Step(NamedTuple):
    """One 2-isogeny: its domain, its codomain, and Velu's two constants."""
    domain: Curve
    codomain: Curve
    kernel_x: Fp2
    t: Fp2


def two_isogeny(curve: Curve, kernel: Point) -> Step:
    """The 2-isogeny with kernel {O, kernel}; kernel must have order two."""
    if not F.is_zero(kernel.y):
        raise ValueError("kernel generator is not a point of order two")
    p = curve.p
    t = F.add(p, F.scale(p, F.sqr(p, kernel.x), 3), curve.a)
    w = F.mul(p, kernel.x, t)
    codomain = Curve(
        p,
        F.sub(p, curve.a, F.scale(p, t, 5)),
        F.sub(p, curve.b, F.scale(p, w, 7)),
    )
    return Step(curve, codomain, kernel.x, t)


def push(step: Step, point: MaybePoint) -> MaybePoint:
    """The image of `point` under the step; the kernel maps to infinity."""
    if point is None:
        return None
    p = step.domain.p
    shifted = F.sub(p, point.x, step.kernel_x)
    if F.is_zero(shifted):
        return None
    ratio = F.div(p, step.t, shifted)
    x = F.add(p, point.x, ratio)
    y = F.mul(p, point.y, F.sub(p, F.ONE, F.div(p, step.t, F.sqr(p, shifted))))
    return Point(x, y)


def two_torsion(curve: Curve, group_order: int) -> List[Point]:
    """The three points of order two, in a canonical order.

    Found by multiplying public pseudo-random points by the odd cofactor rather
    than by factoring the cubic, which keeps the field layer free of root
    finding for cubics.
    """
    if group_order % 2 != 0:
        raise ValueError("group order must be even")
    cofactor = group_order // 2
    found: List[Point] = []
    for counter in range(4096):
        candidate = C.multiply(curve, cofactor, C.point_from_x_counter(curve, b"torsion", counter))
        if candidate is None or not F.is_zero(candidate.y):
            continue
        if all(candidate.x != seen.x for seen in found):
            found.append(candidate)
        if len(found) == 3:
            break
    if len(found) != 3:
        raise ArithmeticError(f"found {len(found)} points of order two, expected 3")
    return sorted(found, key=lambda point: (point.x.a, point.x.b))


def _kernel_choice(label: bytes, index: int, count: int) -> int:
    digest = hashlib.shake_256(label + b"|step|" + str(index).encode()).digest(8)
    return int.from_bytes(digest, "big") % count


def walk_step(curve: Curve, group_order: int, label: bytes, index: int,
              came_from: Optional[Fp2]) -> Step:
    """One public step of the walk, never the dual of the step just taken.

    `came_from` is the kernel x-coordinate of the dual of the previous step, or
    None at the start of the walk.
    """
    kernels = [kernel for kernel in two_torsion(curve, group_order)
               if came_from is None or kernel.x != came_from]
    if not kernels:
        raise ArithmeticError("every kernel would backtrack")
    return two_isogeny(curve, kernels[_kernel_choice(label, index, len(kernels))])


def dual_kernel_x(step: Step, group_order: int) -> Fp2:
    """The kernel of the dual step, as an x-coordinate on the codomain.

    The dual of a 2-isogeny has kernel the image of the domain's 2-torsion that
    is not the step's own kernel; equivalently, the image of any point of order
    four above the kernel.
    """
    for kernel in two_torsion(step.domain, group_order):
        if kernel.x == step.kernel_x:
            continue
        image = push(step, kernel)
        if image is not None and F.is_zero(image.y):
            return image.x
    raise ArithmeticError("dual kernel not found")


class WalkState(NamedTuple):
    """How far the walk has got, and what it is carrying.

    `taken` counts 2-isogenies, not epochs, so the walk can be resumed in the
    middle of an epoch. `came_from` is the kernel the next step must not take.
    """
    taken: int
    curve: Curve
    carried: Tuple[MaybePoint, ...]
    came_from: Optional[Fp2]


def start(curve: Curve, carried: Tuple[MaybePoint, ...]) -> WalkState:
    return WalkState(0, curve, carried, None)


def advance(state: WalkState, group_order: int, label: bytes, steps: int) -> WalkState:
    """`steps` further 2-isogenies, pushing the carried points along.

    This is the sequential work: each step needs the curve the previous step
    produced, so the only way to reach step k is to take the k steps.
    """
    current = state
    for _ in range(steps):
        step = walk_step(current.curve, group_order, label, current.taken, current.came_from)
        current = WalkState(
            current.taken + 1,
            step.codomain,
            tuple(push(step, point) for point in current.carried),
            dual_kernel_x(step, group_order),
        )
    return current
