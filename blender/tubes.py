"""Sweep circular sections along a polyline, with caps or a cyclic seam."""

from math import cos, pi, sin

from mathutils import Vector

SIDES = 24
CAP_STEPS = SIDES // 4
CIRCLE = [(cos(2*pi*i/SIDES), sin(2*pi*i/SIDES)) for i in range(SIDES)]


def path_frames(points, closed):
    """Use bisectors at bends and parallel transport to avoid axial twist."""
    centers = []
    for xyz in points:
        point = Vector(xyz)
        if not centers or (point - centers[-1]).length_squared > 0:
            centers.append(point)
    if len(centers) < 2:
        raise ValueError("a tube needs at least two distinct locations")

    segments = [(b - a).normalized() for a, b in zip(centers, centers[1:])]
    if closed:
        # The repeated endpoint supplies the final segment, not another ring.
        centers.pop()
        if len(centers) < 3:
            raise ValueError("a loop needs at least three distinct locations")
    previous = segments[0]
    normal = previous.orthogonal().normalized()
    for i, center in enumerate(centers):
        incoming = segments[i - 1] if closed or i else segments[0]
        outgoing = segments[min(i, len(segments) - 1)]
        tangent = incoming + outgoing
        if tangent.length_squared < 1e-12:
            raise ValueError("a tube cannot reverse direction exactly at a bend")
        tangent.normalize()
        normal = previous.rotation_difference(tangent) @ normal
        binormal = tangent.cross(normal).normalized()
        normal = binormal.cross(tangent)
        yield center, tangent, normal, binormal
        previous = tangent


def tube(frames, radius, closed):
    """Return outward-wound faces with shared rings at joins."""
    vertices = []
    faces = []

    def ring(frame, latitude=0):
        center, tangent, normal, binormal = frame
        origin = center + radius * sin(latitude) * tangent
        size = radius * cos(latitude)
        base = len(vertices)
        vertices.extend(origin + size * (x * normal + y * binormal)
                        for x, y in CIRCLE)
        if base == 0:
            return
        for i in range(SIDES):
            a = base + i
            b = base + (i + 1) % SIDES
            if base == 1:
                faces.append((0, b, a))
            else:
                faces.append((a - SIDES, b - SIDES, b, a))

    start, end = frames[0], frames[-1]
    if closed:
        for frame in frames:
            ring(frame)
        # Transport the last normal onto the first tangent. Match the nearest
        # angular sample to keep the seam twist below half a ring step.
        normal = end[1].rotation_difference(start[1]) @ end[2]
        shift = max(range(SIDES), key=lambda i: normal.dot(vertices[i] - start[0]))
        base = len(vertices) - SIDES
        for i in range(SIDES):
            j = (i + 1) % SIDES
            faces.append((base + i, base + j, (j + shift) % SIDES, (i + shift) % SIDES))
        return vertices, faces

    vertices.append(start[0] - radius * start[1])
    step = pi / (2 * CAP_STEPS)
    for i in range(1 - CAP_STEPS, 0):
        ring(start, i * step)
    for frame in frames:
        ring(frame)
    for i in range(1, CAP_STEPS):
        ring(end, i * step)

    pole = len(vertices)
    vertices.append(end[0] + radius * end[1])
    base = pole - SIDES
    for i in range(SIDES):
        faces.append((base + i, base + (i + 1) % SIDES, pole))
    return vertices, faces
