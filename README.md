ncrystal-geant4
===============

This package faciliates the usage of low energy neutron scattering physics
provided by NCrystal, in the Geant4 simulation framework. Specifically, it
allows users of HP physics models, to initialise selected G4Materials based on
NCrystal cfg-strings, and to let NCrystal take over the scattering physics of
low energy (<5eV) neutrons in those volumes (other particles and physics will
still be handled by the usual Geant4 physics list).

NCrystal works with all of Geant4's reference physics lists. It provides only
the scattering of neutrons below 5 eV, so most users will still want one of the
HP physics lists (like QGSP_BIC_HP), which describe the absorption of neutrons
in detail (also below 5 eV), as well as all their interactions at higher
energies. Physics lists without HP kill neutrons after 10 microseconds, which is
too short for thermal neutrons, so when used with such a physics list, NCrystal
removes this time limit. To keep it, call
`G4NCrystal::enableNeutronTimeLimitRemoval(false)` before `G4NCrystal::install()`
(or, when using the Geant4 biasing framework, before `runManager->BeamOn(..)`).
Multi-threaded Geant4 simulations are supported when NCrystal is used through
the Geant4 biasing framework, as shown in `example_bias/`, while
`G4NCrystal::install()` only supports sequential simulations.

To use the NCrystal-Geant4 bindings, one must:

1. Install NCrystal (4.4.6 or later) and Geant4 (11.3 or later). Although it is possible to build both projects
   manually, it should be noted that both are available on conda-forge. If not
   using conda, note that NCrystal is also available on PyPI, so assuming
   Geant4 has already been installed in another manner, it might be possible to
   simply complete the setup by a `pip install NCrystal`.
2. Install ncrystal-geant4. This can be done by `pip install ncrystal-geant4`,
   or alternatively by cloning the repository at
   https://github.com/mctools/ncrystal-geant4 and setting the CMake
   variable `NCrystalGeant4_DIR` to point at the `src/ncrystal_geant4/cmake`
   subdir of the cloned repo.
3. Edit your projects CMakeLists.txt to add a `find_package(NCrystalGeant4)`
   statement, and adding the `NCrystalGeant4::NCrystalGeant4` target as a
   dependency of the Geant4 application you are building.
4. Edit your C++ code and include the header file
   `G4NCrystal/G4NCrystal.hh`. Then create NCrystal materials based on NCrystal
   cfg-strings like `"Al_sg225.ncmat;temp=80K"` using code such as:
   ```
   G4Material * myMat = G4NCrystal::createMaterial("Al_sg225.ncmat;temp=80K");
   ```
   Finally, one must inject the NCrystal physics process into the physics list
   by placing a statement like:
   ```
   G4NCrystal::install();
   ```
   Crucially, such a statement must be placed _after_ `runManager->Initialize()`
   and _before_ `runManager->BeamOn(..)` is called.

   Alternatively, inject NCrystal physics via the Geant4 biasing framework. See
   the example in the `example_bias/` folder next to this README file (or find
   it online at
   https://github.com/mctools/ncrystal-geant4/tree/HEAD/example_bias )

For actual examples using the recipes above, see the `example/` and
`example_bias` folders next to this README file (or find them online at
https://github.com/mctools/ncrystal-geant4/tree/HEAD/example and
https://github.com/mctools/ncrystal-geant4/tree/HEAD/example_bias ).

## Contributing

Questions, bug reports, and contributions are welcome, see
[CONTRIBUTING.md](CONTRIBUTING.md) and our [code of
conduct](CODE_OF_CONDUCT.md).
