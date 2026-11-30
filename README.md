# MD Topology for ChimeraX

This installable ChimeraX bundle reads AMBER PARM7/PRMTOP and CHARMM PSF into
ChimeraX atomic models. Atom names, residue membership, and explicit bonds
come from the topology. Each trajectory frame becomes a ChimeraX coordinate
set. Keep the topology and trajectory in the same atom order.

## Install

In the ChimeraX command line, install the [bundled wheel](dist/chimerax_mdtopology-0.1.0-py3-none-any.whl). Use its absolute
path if ChimeraX's working directory is elsewhere.

```text
toolshed install dist/chimerax_mdtopology-0.1.0-py3-none-any.whl userOnly true noDeps true
```

To build and install from source, use
`devel install . user true noDeps true`.
The bundle was tested on ChimeraX 1.13rc and uses its atomic and MD libraries.

## Open a topology and trajectory

```text
open step3_input.parm7 coords equil2.nc
open step3_input.psf format mdpsf coords equil2.nc
```

The explicit `format mdpsf` selects the bundle's PSF reader when ChimeraX's
own PSF reader is installed. In an interactive graphical session, omitting
`coords` prompts you to choose a coordinate file. Multi-frame models open
with the coordinate-set slider by default.

AMBER NetCDF is identified by its file contents, so a filename such as
`mdcrd` works if it contains NetCDF frames. For an ASCII AMBER trajectory,
the bundle uses the PARM7 periodic-box flag by default. With PSF, supply
`hasBox true` if each frame is followed by three box lengths or
`hasBox false` if there are no box records.

```text
open step3_input.psf format mdpsf coords trajectory.mdcrd hasBox true start 1 step 10 end 1000
```

`start` and `end` are inclusive and one-based. DCD, XTC, and TRR are
passed to ChimeraX's existing trajectory readers. The bundle imports
structure and coordinates for visualization. Force-field parameters and
periodic box vectors are outside its scope.
