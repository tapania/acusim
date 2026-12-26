# Fields, rooms and impulse response

[Implementation](../src/space.cpp) · [Tests](../tests/test_space.py) · [Python API](../python/acusim/__init__.py)

| Starter job | Run | Assumptions |
|---|---|---|
| [field](../studies/workflows/field.json) | `simulate` | `points_mm` replaces direction and distance. Keep probes in air, off the boundaries. |
| [room](../studies/workflows/room.json) | `room` | Rectangular image paths. Locations in m. Absorption follows x−, x+, y−, y+, z−, z+. Modes and decay are separate estimates. |
| [impulse](../studies/workflows/impulse.json) | `impulse` | Band-limited periodic inverse transform. Check window length, sample rate, taper and wraparound. |

Use `build/acusim job room | build/acusim room -`. [probe_plane](../python/acusim/design.py) generates microphone coordinates. Piston probes must be forward of all baffles. [Round horns](horn.md) support close measurements. [3D horns](horn3d.md) also support internal probes. Room paths use directional far fields and omit scattering by furniture.
