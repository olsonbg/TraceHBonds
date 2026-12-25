"""Sweep circular sections along a polyline, from start pole to end pole."""

from math import cos, pi, sin

from mathutils import Vector

SIDES = 24
CAP_STEPS = SIDES // 4
CIRCLE = [(cos(2*pi*i/SIDES), sin(2*pi*i/SIDES)) for i in range(SIDES)]


def path_frames(points):
    """Use bisectors at bends and parallel transport to avoid axial twist."""
    centers = []
    for xyz in points:
        point = Vector(xyz)
        if not centers or (point - centers[-1]).length_squared > 0:
            centers.append(point)
    if len(centers) < 2:
        raise ValueError("a tube needs at least two distinct locations")

    segments = [(b - a).normalized() for a, b in zip(centers, centers[1:])]
    previous = segments[0]
    normal = previous.orthogonal().normalized()
    for i, center in enumerate(centers):
        incoming = segments[max(0, i - 1)]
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


def capped_tube(frames, radius):
    """Return outward-wound faces with one shared ring at each cap join."""
    vertices = []
    faces = []

    def ring(frame, latitude=0):
        center, tangent, normal, binormal = frame
        origin = center + radius * sin(latitude) * tangent
        size = radius * cos(latitude)
        base = len(vertices)
        vertices.extend(origin + size * (x * normal + y * binormal)
                        for x, y in CIRCLE)
        for i in range(SIDES):
            a = base + i
            b = base + (i + 1) % SIDES
            if base == 1:
                faces.append((0, b, a))
            else:
                faces.append((a - SIDES, b - SIDES, b, a))

    start, end = frames[0], frames[-1]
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
