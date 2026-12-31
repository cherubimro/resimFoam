# sqc-plane-windows — windows bounded by one or two cut planes

State: **run (2026-11-23, coarse mesh)**: `PLANES=1` to `6` and one
tilted plane all pass. `resimInit` found the kept boundaries by itself every
time, every replay reached its end and the probe velocities stayed within the
25 % limit of the test.

A window does not have to be a box inside the flow. Its edge is made of

- **cut surfaces** — faces that were interior faces of the source; the store
  holds their data (mode 3) or the band beside them (modes 1 and 2);
- **boundaries of the source** that happen to lie on the window's edge — these
  are kept as patches of the window with the source's own conditions, and
  nothing is stored for them.

A box with six cut sides is one case. This test runs the two smallest ones on
the square cylinder:

| `PLANES` | window | cut surfaces | kept from the source |
|---|---|---|---|
| 1 (default) | everything downstream of the plane x = 0.10 | 1 plane | `outlet`, `sides`, `lowerUpper` |
| 2 | the slab 0.10 < x < 0.45 across the whole section | 2 planes | `sides`, `lowerUpper` |

    COARSE=1 ./Allrun               # one plane
    PLANES=2 COARSE=1 ./Allrun      # two planes

## How the window is given

By its cut planes, each as a point on the plane and the normal pointing out of
the window:

    planes ( ((0.10 0 0) (-1 0 0)) );                          // one plane
    planes ( ((0.10 0 0) (-1 0 0)) ((0.45 0 0) (1 0 0)) );     // a slab

Three to six planes work the same way (six give a box of any orientation). A
`box` whose other sides lie outside the source does the same for axis-aligned
planes; a window of any other shape is a `cellZone`, or a list of cells
(`cellZone <name>; zoneFile "<file>";`).

### Orientation, staircase, moving sources

Planes may have any orientation: the normal is normalised by the code and a zero normal is refused. A cell belongs to the window when ALL its vertices are on the inner side of every plane. A plane that follows a surface of the mesh is therefore cut exactly; a tilted plane, or one that falls between two mesh surfaces, is cut along a staircase of mesh faces that lies just inside the plane, never outside it. Example (coarse square-cylinder test, 2026-11-23): `planes ( ((0.10 0 0) (-1 0.3 0)) )` gives 2280 cut faces lying between 0.6 mm and 17 mm inside the plane, none outside. On a source with a moving zone (a rotor behind a sliding interface) the planes are applied once, to the mesh as it stands when the extraction is set up; the set of cells is then fixed. The natural use is planes in the STATIONARY parts, for instance one before the rotor and one after it: the window then holds the whole moving zone with both sides of its sliding interface, its cut faces lie on stationary cells only, and it is replayed as a fixed window whose inside moves as the source's (resimInit keeps the interface patches and copies the source's dynamicMeshDict). A plane (or any other edge of a window) that goes through a moving zone or across its sliding interface is NOT supported and is refused with a message: blades would cross the edge of the window and the cut faces would change at every step. The alternatives are: planes in the stationary parts with the whole rotor inside; a stationary window that ends at the sliding interface; a window entirely inside the moving zone (a rotating window, or its co-rotating twin), which follows the blade and is better given as a cellZone, a box or a cylinder. The planes are not re-applied at later times.

`PLANES=3`, `4`, `5`, `6` add the planes y = 0.175, y = -0.175 (the `sides` walls are then cut away), z = 0.02 and z = 0.37 in turn (6 = the box of the other tests).

## What resimInit does with the kept boundaries

Every patch kept from the source is classified, field by field, by the type
of its condition (the list is printed in `log.resimInit`):

- **local** conditions (they need only the cell beside the face: `fixedValue`,
  `zeroGradient`, `slip`, `inletOutlet`, wall functions ...) are taken over,
  with their **non-uniform values copied face by face** from the source at the
  window's start time (`-rebuildMesh` gives resimInit the face map when the
  store already holds the window mesh);
- **cyclic / AMI** patches only when the window holds both halves;
- conditions over the **whole patch** (flow rate, mean) only when the window
  holds the whole patch;
- **mapped / non-local** conditions, and unknown or coded types, are refused;
- conditions **with memory** (`advective`, `waveTransmissive`) only with their
  state taken from the source at the start time.

A refusal names the patch, the field and the type and gives the two ways out:
a larger window, or the patch stored as a cut boundary (`cutPatches (<patch>);`
in `resimExtract`, `resimInit -cutPatches "(<patch>)" -lInf <L>`).
`-allowPatchTypes "(<type>)"` declares a type local. Every face of the
window's edge therefore has a rule: stored data, or a condition that was
checked.

In resimFoam 1.1 a patch named `outlet` was skipped by `resimInit` (the name
was reserved for a patch it can make itself) and non-uniform values became
zeros; the one-plane window of this test did not start without a script that
wrote the outlet entries by hand. 1.2 needs no such script.
