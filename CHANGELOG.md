# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](http://semver.org/spec/v2.0.0.html).

User-visible changes to PQAnalysis are documented here. Build, CI, test, and
implementation changes are documented in
[DEV-CHANGELOG.md](DEV-CHANGELOG.md).

## Next Release

<!-- insertion marker -->
## [v1.12.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.12.0) - 2026-12-18

### New Features

- `traj2extxyz --test-ratio R` writes a random fraction R of the frames to `<output>_test` and the rest to the output file (#375).
- Read PQ Zarr trajectories (`traj_format = zarr`, `.zarr` directories) with `TrajectoryReader` and the analyses, with the same frames as the H5MD reader; this needs the optional `zarr` package (`pip install PQAnalysis[zarr]`) (#373).

### Changes

- `build_nep_traj` is removed: use `traj2extxyz --extxyz-profile nep --test-ratio R` on PQ extended xyz output, and join several runs with `cat` first (#375).

### Bug Fixes

- The `ase` and `nep` extxyz profiles convert energies and forces with the exact electronvolt (1.602176634e-19 J); the old value was 4.4e-7 off (#400).
- `traj2extxyz` now converts velocities for the `ase` and `nep` profiles: Angstrom per ASE time unit for `ase` and Angstrom/fs for `nep`, instead of PQ's Angstrom/s (a factor of about 1e-14 and 1e-15).
- The `nep` and `ase` extxyz profiles write the stress with the opposite sign of PQ, as GPUMD and ASE expect; GPUMD rejected frames that had both virial and stress (#375).
- PQ extended xyz files (`units=pq`) are read with the virial row by row, as PQ writes it, so `frame.virial` equals the `.vir` tensor instead of its transpose; `traj2extxyz` no longer swaps the off-diagonal virial components in the `nep` and `ase` profiles (#395).
- `traj2extxyz` converts H5MD (`.h5md`, `.h5`), Zarr (`.zarr`) and ASE (`.traj`) trajectories with every profile and `--test-ratio`, keeping their energies, forces, velocities and charges, instead of stopping with a traceback; other inputs such as velocity files are a clear error (#392).

### Performance

- Read extended xyz trajectories about 4 times faster, for example 150 frames of 6000 atoms in about 3.5 s instead of 17 s.

## [v1.11.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.11.0) - 2026-12-06

### Bug Fixes

- Read restart files with the `!META_DATA` lines written by newer PQ versions (any key is ignored); files without metadata are read as before.

## [v1.10.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.10.0) - 2026-11-27

### New Features

- `add_molecules` now writes the molecules placed so far when it is stopped (Ctrl+C or SIGTERM) or cannot place a molecule within `--max-iter`, and logs how many it placed; before, it wrote nothing (#341).
- The rdf, msd and vacf commands accept `--mode o` to overwrite existing output, log and export files, or `--mode a` to append. The "file already exists" error and `--help` now name this option (#320).
- Read ASE trajectories (`traj_format = ase`, `.traj` files) with `TrajectoryReader` and the analyses, converted to PQ units; this needs the optional `ase` package (`pip install PQAnalysis[ase]`) (#364).
- `pqanalysis convert` reads PQ and QMCFC `.en` energy files and writes CSV, TSV, XVG or native text, with the column names from the `.info` file as headers and XVG legends and the simulation time as XVG x axis; `--energy`, `--info-file`, `--timestep` and `--engine` cover other file names, QMCFC and step-to-ps conversion (#343).
- The `.en` XVG export opens readable in xmgrace: each non-zero energy (up to 4) gets its own stacked graph with "Simulation time [ps]" and "E(TOT) [kcal/mol]" labels, colours and decimal ticks; other columns are hidden sets. `--y` plots chosen quantities, one graph per unit. CSV/TSV headers carry units (`E(TOT) [kcal/mol]`) for pandas (#343).
- Convert an ordered CIF to a PQ restart with explicit supercell repeats and unresolved occupancy checks.
- Energy files that start with the PQ header (`# PQ energy file` and a `#NAME[unit] ...` column line above the data) are read without the `.info` file, also by `pqanalysis convert`; step counts become ps with the header timestep as before, and files without the header still use `.info` (#343).
- PQ energy files whose header names the first column `STEP[-]` (new PQ name) are read exactly like files with the old `SIMULATION-TIME[step]` column, also by `pqanalysis convert`.
- Read PQ H5MD trajectories (`traj_format = h5md`, `.h5md` or `.h5` files) with `TrajectoryReader` and the analyses; this needs the optional `h5py` package (`pip install PQAnalysis[h5md]`) (#333).
- `parm2pq` writes `long_range = wolf` for a periodic box and `none` only for the vacuum box; `--long-range` overrides it (#351).
- Add `parm2pq`: it converts an AMBER, CHARMM or GROMACS force field with its coordinates into PQ setup files (moldescriptor, topology, parameter, intra non-bonded and start file) plus the matching input keys. It needs ParmEd (`pip install PQAnalysis[ff]`) and stops for terms PQ cannot evaluate, such as CMAP (#342).
- PyPI now has prebuilt wheels for Linux (x86_64, aarch64), macOS (arm64, x86_64) and Windows (x86_64) for Python 3.12 to 3.14, so `pip install pqanalysis` no longer needs a C compiler on these platforms.
- Prepare an ff14SB/TIP3P protein box and export AMBER input for parm2pq. (#370)
- `traj2extxyz` converts the extended xyz files written by PQ (`traj_format = extxyz`) to the `ase` or `nep` profile, and marks every written file with its units (#324).

### Bug Fixes

- `add_molecules` with `CONSTANT_SEED` no longer tries the same positions for every molecule, so large fills finish again (#349).
- Reading an energy file without a `.info` file next to it no longer prints a "File ... not found" error, because that file is optional (#343).
- `traj2extxyz --extxyz-profile nep` now writes files that GPUMD NEP can read; before, NEP stopped with "'species' is missing in properties" (#315).
- `traj2extxyz --extxyz-profile nep` writes `H` for deuterium and tritium, which GPUMD NEP needs, and stops with a clear error for dummy atoms, which NEP cannot use (#321).
- `parm2pq --shake-h` keeps rigid water with an H-H bond (tleap TIP3P) rigid with M-SHAKE, so PQ runs with the default SHAKE iterations (#356).
- The `rdf` log now prints the unit as `Å` instead of `b'\xe2\x84\xab'` (#352).
- Selections in input files can now be quoted, e.g. `target_selection = "elem(O)|elem(H)"`, and empty ranges such as `304..4822..3` log a warning (#357).
- Fix traj2qmcfc ignoring the --mode option: appending (--mode a) or overwriting (--mode o) an existing output file did not work, the default write mode was always used.
- `TrajectoryWriter` now stops with an error for a format it cannot write, such as `h5md` or `auto`; before, it wrote nothing and gave no error (#334).

### Performance

- `add_molecules` checks for overlaps faster: placing 300 waters around a small protein takes 15 s instead of 31 s, and the output for a fixed seed is unchanged (#341).

### Documentation

- Add a tutorial that takes a solvated protein (Trp-cage, AMBER ff14SB + TIP3P) from the PDB file through `parm2pq` to a PQ NVT and NPT run and its analysis, plus a "Before you start" note and a troubleshooting list on the force-field import page.
- Correct the help text of xyz2rst --randomize: it displaces the positions with a normal distribution of the given standard deviation (it was described as randomizing the atom order).

## [v1.9.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.9.0) - 2026-11-15

### New Features

- Add the input-file key target_com to the msd command: the mean square displacement and the diffusion coefficients of the centers of mass of molecules can be run from an input file; the restart_file and moldescriptor_file keys are required for it and inferred beside the trajectory like for the RDF.
- Add target_com to the MSD class: the mean square displacement and the diffusion coefficients of the centers of mass of molecules, with the molecules taken from the residues of the topology (restart file with moldescriptor file) and the selection choosing the atoms that define each center; the MSD is the mean over the molecules.
- Add the input-file key target_com to the vacf command: the velocity autocorrelation function (and spectrum) of the centers of mass of molecules can be run from an input file; the restart_file and moldescriptor_file keys are required for it and inferred beside the trajectory like for the RDF and MSD; it cannot be combined with the charge-flux keys.
- Add target_com to the VACF class: the velocity autocorrelation function of the centers of mass of molecules (the mass weighted mean of the velocities of their atoms), with the molecules taken from the residues of the topology and the selection choosing the atoms that define each center; not available together with the charge-flux mode.

### Bug Fixes

- The msd, vacf and check_momentum commands stop right away when an output, log or export file already exists, instead of after the trajectory has been read (#309).
- Fix PQ energy time axes: step 100 at 0.5 fs is 0.05 ps when an explicit timestep or header is available; legacy counts without a timestep are labelled as steps instead of ps.
- `traj2extxyz --extxyz-profile ase` now writes files that ASE can read when PQ uses deuterium, tritium or dummy atoms (#305).
- The rdf command stops right away when the output or log file already exists, instead of after the trajectory has been read (#307).

## [v1.8.1](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.8.1) - 2026-11-13

### Bug Fixes

- `selection`, `reference_selection` and `target_selection` in input files accept a bare atom index (`72`) or an index range (`72-80`).

## [v1.8.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.8.0) - 2026-11-13

### New Features

- Add a continuous option to traj_to_com_traj and --continuous to traj2com: the centers of mass follow their way over the periodic boundary (also in a box that changes in size), so they can be used for the mean square displacement.
- Combine velocities, forces and charges in the center of mass tools: traj_to_com_traj, traj2com (vel, force and charge files give the center of mass velocities, forces and charges), AtomicSystem.compute_com_atomic_system and center_of_mass_residues, which no longer raises for these data.
- Select molecules by type in the center of mass tools: traj_to_com_traj(by_residue=True, molecule_types=[...]) and traj2com --molecule-type take the name or number of a mol type of the moldescriptor file, and traj2com also the keywords water and ammonia for the mol types named by its WATER_TYPE and AMMONIA_TYPE lines.
- Add by_residue and topology to traj_to_com_traj: the centers of mass are computed per molecule (residue) of the topology, e.g. from a restart file with a moldescriptor file, so molecules of different sizes and types work and no equal group size is needed; the selection picks the atoms that define the center of mass of each molecule.
- The moldescriptor reader keeps the WATER_TYPE and AMMONIA_TYPE numbers as the attributes water_type and ammonia_type, and logs a warning if they point to a mol type that is not in the file or if the water type is not made of the atoms O, H and H.
- The RDF with reference_com or target_com now also works with centers of mass on one side only (for example oxygens around the centers of the waters); no_intra_molecular removes the pair of an atom with the center of its own molecule, and the density then uses the mean number of remaining targets.
- Add the input-file keys reference_com and target_com to the rdf command: the RDF between the centers of mass of molecules (or of atoms and centers) can be run from an input file; the restart_file and moldescriptor_file are required and inferred beside the trajectory like for no_intra_molecular, so no center of mass trajectory has to be written first.
- Add reference_com and target_com to the RDF class: the radial distribution function between the centers of mass of molecules, with the molecules taken from the residues of the topology (restart file with moldescriptor file) and the selection choosing the atoms that define each center; reference count, density and coordination number then count molecules.
- Add the traj2com command (pqanalysis traj2com) that writes the center of mass trajectory of xyz trajectories for all selected atoms, for groups of N consecutive atoms (--group) or for every molecule (--by-residue with --restart-file and --moldescriptor-file); the Python function is PQAnalysis.tools.traj2com.

### Changes

- traj_to_com_traj with by_residue names the center of mass atoms after the residue name of the molecule (e.g. from the moldescriptor), raises an error for molecules whose atoms spread over half of the box or more around the first atom, and logs a warning for selected atoms with a placeholder mass (X, Q, Cav, Sup).

### Performance

- Speed up traj_to_com_traj, AtomicSystem.compute_com_atomic_system and AtomicSystem.center_of_mass_residues by computing the centers of mass of all groups in one vectorized step; on 2000 water molecules about 75 times faster (1.7 s and 2.6 s down to about 20 ms and 35 ms). Results are unchanged.

## [v1.7.1](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.7.1) - 2026-09-21

### Maintenance

- Republish the v1.7.0 runtime and library sources from the corrected active Git history. Only `CHANGELOG.md` differs from v1.7.0.

## [v1.7.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.7.0) - 2026-09-20

<small>[Compare with v1.6.0](https://github.com/MolarVerse/PQAnalysis/compare/v1.6.0...v1.7.0)</small>

### Docs

- correct five claims and cut restated sentences ([5ddcc8a](https://github.com/MolarVerse/PQAnalysis/commit/5ddcc8a23119b909acd7e5ff3aa597711ecf5f91) by Josef M. Gallmetzer).
- drop figure captions ([6a0502d](https://github.com/MolarVerse/PQAnalysis/commit/6a0502d3341c9bb8e814eb940b68b39bb8e76280) by Josef M. Gallmetzer).
- introduce every table and code block in the surrounding text ([53579dc](https://github.com/MolarVerse/PQAnalysis/commit/53579dc866b125ced649ff328fb3bc5423075825) by Josef M. Gallmetzer).
- drop table captions ([38b2f7a](https://github.com/MolarVerse/PQAnalysis/commit/38b2f7ab0310580803b82907b99796a538a21258) by Josef M. Gallmetzer).
- left-align tables and captions with the text column ([6a101e8](https://github.com/MolarVerse/PQAnalysis/commit/6a101e824abc319fc8c01df39ef5f57685059dab) by Josef M. Gallmetzer).
- make every example runnable as written ([8b14c5e](https://github.com/MolarVerse/PQAnalysis/commit/8b14c5e4bab5dfc74fcc4ac81a57ef0068d44413) by Josef M. Gallmetzer).
- split method pages into usage and theory/validity subpages ([ac60967](https://github.com/MolarVerse/PQAnalysis/commit/ac60967972d7b3ed08b3c26bddb202b4927f80f6) by Josef M. Gallmetzer).
- replace em-dash asides and bold-lead bullets ([aa66b6a](https://github.com/MolarVerse/PQAnalysis/commit/aa66b6abc352acef22d22e20938979fd77cbd5f7) by Josef M. Gallmetzer).
- remove repeated snippets and boilerplate closers ([8d91152](https://github.com/MolarVerse/PQAnalysis/commit/8d911522fdfc8be62b68ecea1267f86d32e502c3) by Josef M. Gallmetzer).
- correct claims the code disproves ([a663e96](https://github.com/MolarVerse/PQAnalysis/commit/a663e967ff1b919686397b4f854056730ba587f7) by Josef M. Gallmetzer).
- drop the GitHub tree URL for examples/water ([b2093bf](https://github.com/MolarVerse/PQAnalysis/commit/b2093bf84cff9a005e56f9d3fbe9f0f26b557339) by Josef M. Gallmetzer).
- point recipes at the water fixture and raise vibrations input ([b6713c0](https://github.com/MolarVerse/PQAnalysis/commit/b6713c02f72f20634579115a17a39a44d1c3fb12) by Josef M. Gallmetzer).
- add a load-RDF-MSD-figure workflow ([a256aa4](https://github.com/MolarVerse/PQAnalysis/commit/a256aa4f594c8b1ee5b8b68a25b3eb6156cf3e22) by Josef M. Gallmetzer).
- document the atom selection language ([40bc540](https://github.com/MolarVerse/PQAnalysis/commit/40bc54028b765e9cccc2cf5d1ebdfdb6d090fbde) by Josef M. Gallmetzer).
- add a checkout-only water tutorial fixture ([5d9cce1](https://github.com/MolarVerse/PQAnalysis/commit/5d9cce15415cb1c01d5060c80d3e0019909523fc) by Josef M. Gallmetzer).
- teach the Python analysis API with worked recipes ([44ca86d](https://github.com/MolarVerse/PQAnalysis/commit/44ca86d8cbf1cd31bedc9a42ac59e96645a37709) by Josef M. Gallmetzer).
- align guides with current RDF and single-use run() behavior ([f0ebda3](https://github.com/MolarVerse/PQAnalysis/commit/f0ebda36e3c765a18f6e3a07a31abf951f723bd0) by Josef M. Gallmetzer).
- document the physics, its sources and its limits ([9617d00](https://github.com/MolarVerse/PQAnalysis/commit/9617d00c37fc803e0003e1b6514f69e2a79dfc69) by Josef M. Gallmetzer).
- validate the command tables against the CLI registry ([4c7384c](https://github.com/MolarVerse/PQAnalysis/commit/4c7384cafa53ca0fc566f68de2ba103aeb27ec79) by Josef M. Gallmetzer).
- fix deploy, sitemap and reference accuracy ([c82230c](https://github.com/MolarVerse/PQAnalysis/commit/c82230c0cbfc433a5e8f612ee42ed6a579683c65) by Josef M. Gallmetzer).
- clarify VACF apodization ([579e249](https://github.com/MolarVerse/PQAnalysis/commit/579e249240a74d1af7fa39d4507a650a3d2e0e59) by Josef M. Gallmetzer).
- use representative VACF model ([00efc6e](https://github.com/MolarVerse/PQAnalysis/commit/00efc6e521480bebce34905c2a6b6ddc11d0ad99) by Josef M. Gallmetzer).
- fix compact layout and prose ([419798b](https://github.com/MolarVerse/PQAnalysis/commit/419798b5714d0366e6ba1e1ca7548b88b81350f1) by Josef M. Gallmetzer).
- refine VACF notation and figure ([886a166](https://github.com/MolarVerse/PQAnalysis/commit/886a16605431b84b6374f0c4805852de086011ad) by Josef M. Gallmetzer).
- expose developer interfaces ([cc58cb7](https://github.com/MolarVerse/PQAnalysis/commit/cc58cb7f259ba1bc0ab86e406d4b8fc1c5d42219) by Josef M. Gallmetzer).
- refine scientific presentation ([ffe2b9a](https://github.com/MolarVerse/PQAnalysis/commit/ffe2b9a6eba4440b903126ae73483753d9e107ab) by Josef M. Gallmetzer).
- modernize documentation structure ([486d216](https://github.com/MolarVerse/PQAnalysis/commit/486d216bf76842d4b2dc1249acf140487059eeb5) by Josef M. Gallmetzer).

### Features

- resolve input-file filenames relative to the input file ([ed5615b](https://github.com/MolarVerse/PQAnalysis/commit/ed5615bda98c04e6d277e1a3c97a11a53b3afc83) by Josef M. Gallmetzer).

### Bug Fixes

- copy the cell in AtomicSystem.__getitem__ ([4f921e3](https://github.com/MolarVerse/PQAnalysis/commit/4f921e34de723a9278634b7634116bd2a55efe74) by Josef M. Gallmetzer).
- treat selection=None as all atoms per frame in traj_to_com_traj ([44c76d2](https://github.com/MolarVerse/PQAnalysis/commit/44c76d2de20e9687d70a957137f1b43bef488eb4) by Josef M. Gallmetzer).
- return read-only copies from Cell box_lengths and box_angles ([2de6a16](https://github.com/MolarVerse/PQAnalysis/commit/2de6a16b050273f41d01c5a2bb91edbfc923553f) by Josef M. Gallmetzer).
- deep-copy cells in AtomicSystem and frames in Trajectory ([013ff3e](https://github.com/MolarVerse/PQAnalysis/commit/013ff3e7b2109cde5e0a1bae8f1b387c50d82d08) by Josef M. Gallmetzer).
- reject a second run() on Momentum ([45e7559](https://github.com/MolarVerse/PQAnalysis/commit/45e7559f07d2a702cf1b09838888a64585a4ade9) by Josef M. Gallmetzer).
- accept positions-only restart atom lines on read ([b10899b](https://github.com/MolarVerse/PQAnalysis/commit/b10899b73ab3456d5b66d7d80e674a5a30249919) by Josef M. Gallmetzer).
- keep wavenumber grid strictly below its upper bound ([b2d76c4](https://github.com/MolarVerse/PQAnalysis/commit/b2d76c47c92a234ea6f3760ff354723cc9d8a2d2) by Josef M. Gallmetzer).
- make MDEngineFormat.is_qmcfc_type match its name ([6c27930](https://github.com/MolarVerse/PQAnalysis/commit/6c279308e05b98b8072b37c0e99de577e1a5cd06) by Josef M. Gallmetzer).
- validate virial and stress file lines on read ([ed9b6ec](https://github.com/MolarVerse/PQAnalysis/commit/ed9b6ecbf0a948243d9383f2f788a3f8db57282e) by Josef M. Gallmetzer).
- reject second run() call on RDF, MSD and VACF ([086a966](https://github.com/MolarVerse/PQAnalysis/commit/086a966a1cbca91ab689acebd90b69b1d4bb5171) by Josef M. Gallmetzer).
- validate rdf selections, delta_r and cell volume ([4741000](https://github.com/MolarVerse/PQAnalysis/commit/474100090e19cc55dd332c79459e5a6b476cc0f6) by Josef M. Gallmetzer).
- resolve abbreviated root options in lazy CLI dispatch ([ed68c57](https://github.com/MolarVerse/PQAnalysis/commit/ed68c57e30cddca48d9e008e2bd1fe5bb530ef10) by Josef M. Gallmetzer).
- reject moldescriptor blocks with missing atom lines ([35046e1](https://github.com/MolarVerse/PQAnalysis/commit/35046e127c02df9a638cabe6a554a6c46f6982c1) by Josef M. Gallmetzer).
- guard log file env var against missing logging level ([9c8389a](https://github.com/MolarVerse/PQAnalysis/commit/9c8389a08ed5daf98b89f105ed81007b27abbb3a) by Josef M. Gallmetzer).
- make NEP test_ratio splitting and trajectory writing work ([6322198](https://github.com/MolarVerse/PQAnalysis/commit/6322198ab21c17641562632032ec248b12e27fb7) by Josef M. Gallmetzer).
- write QMCFC dummy atom for vel, force and charge output ([4a49df4](https://github.com/MolarVerse/PQAnalysis/commit/4a49df45184297d42ade04a519b09f0c9a2e6d4a) by Josef M. Gallmetzer).
- correct box file step indices for unequal trajectories ([c094dfd](https://github.com/MolarVerse/PQAnalysis/commit/c094dfd7e3663e1f0b117fb3c66a57c5f4400c1e) by Josef M. Gallmetzer).
- make AtomicSystem.copy deep-copy arrays and all fields ([0979870](https://github.com/MolarVerse/PQAnalysis/commit/0979870f0670396bf44881ede0d026ab246c33d5) by Josef M. Gallmetzer).
- size legacy RDF histogram from smallest box edge ([4d83948](https://github.com/MolarVerse/PQAnalysis/commit/4d83948648c5c534f50fe7c07d1996b5b3672ba9) by Josef M. Gallmetzer).
- write vel or forces alone in PQ restart files ([e1037d1](https://github.com/MolarVerse/PQAnalysis/commit/e1037d1f95dac7d064b82f09ad9e100ea49ff0c3) by Josef M. Gallmetzer).
- read cells of extended xyz trajectories ([4c02f93](https://github.com/MolarVerse/PQAnalysis/commit/4c02f93cf0ffbb839a488250d239b03316f43d86) by Josef M. Gallmetzer).
- read the command names from the dispatch table ([68efc8d](https://github.com/MolarVerse/PQAnalysis/commit/68efc8decce1bf5e71698a4ac938ba5e7351b6cd) by Josef M. Gallmetzer).
- read the cli registry without importing the dispatcher ([c985244](https://github.com/MolarVerse/PQAnalysis/commit/c98524470726d8e5329469b13e73df2a369b8e36) by Josef M. Gallmetzer).

### Code Refactoring

- remove dead caption plumbing and name plot constants ([e916ae8](https://github.com/MolarVerse/PQAnalysis/commit/e916ae8779c288da3a5375e8f9876c56e0c1562a) by Josef M. Gallmetzer).

## [v1.6.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.6.0) - 2026-08-31

<small>[Compare with v1.5.0](https://github.com/MolarVerse/PQAnalysis/compare/v1.5.0...v1.6.0)</small>

### Docs

- document analysis performance validation ([f3fee7c](https://github.com/MolarVerse/PQAnalysis/commit/f3fee7ca23e7645e8b3290a1faacb4ad4ce37686) by Josef M. Gallmetzer).

### Bug Fixes

- parse paths and unbracketed lists in PQ input files ([3d9a1ac](https://github.com/MolarVerse/PQAnalysis/commit/3d9a1acdca1a8b577a7a8e7a7280ab508a16a4ae) by Josef M. Gallmetzer).
- validate cell box lengths and angles on construction ([a6b45a1](https://github.com/MolarVerse/PQAnalysis/commit/a6b45a10e195073854e9b0b420f64a51c9f9486a) by Josef M. Gallmetzer).
- make --progress flag match its help text ([2eefbb5](https://github.com/MolarVerse/PQAnalysis/commit/2eefbb5281a0bdc2d7763d5de4ef81b38c70300e) by Josef M. Gallmetzer).
- parse xyz2gen --periodic values from the command line ([e346ac3](https://github.com/MolarVerse/PQAnalysis/commit/e346ac33010dfa90853fa8720f5c75b67a136c7d) by Josef M. Gallmetzer).
- accept --n-molecules flag in add_molecules ([514ed60](https://github.com/MolarVerse/PQAnalysis/commit/514ed606ce958cb426bbcccfc7b5ff6027f60bcc) by Josef M. Gallmetzer).
- keep constructor topology when read() gets none ([b0524e9](https://github.com/MolarVerse/PQAnalysis/commit/b0524e9779ee2fa809178c3700c8c1cefd821891) by Josef M. Gallmetzer).
- raise logged errors independently of the logging level ([b94d2d2](https://github.com/MolarVerse/PQAnalysis/commit/b94d2d2e1b6f0c4068aa5e7a46aaa95474debce5) by Josef M. Gallmetzer).
- accept trajectory files on the traj2qmcfc command line ([6bf8369](https://github.com/MolarVerse/PQAnalysis/commit/6bf83692430cc75f99849517df5c3007e746a62a) by Josef M. Gallmetzer).
- read whole integer tokens in selections ([488cda6](https://github.com/MolarVerse/PQAnalysis/commit/488cda6870ce4a82475b7d05274232b37ce58491) by Josef M. Gallmetzer).
- accept the documented numeric hessian_sign values ([7a35ebf](https://github.com/MolarVerse/PQAnalysis/commit/7a35ebf01798f40f380f58eaa85aa27078a6eaa9) by Josef M. Gallmetzer).
- preserve lazy analysis exports ([576eb98](https://github.com/MolarVerse/PQAnalysis/commit/576eb9835df09d292508f49f17dc38e7ea98abd7) by Josef M. Gallmetzer).
- handle empty files in MSD batches ([c5abf83](https://github.com/MolarVerse/PQAnalysis/commit/c5abf8329fe2b55617e4e0a0c7a9e648ed1c7f53) by Josef M. Gallmetzer).
- enforce momentum batch memory cap ([b2317d0](https://github.com/MolarVerse/PQAnalysis/commit/b2317d0ed5f53c01041cc1c8c0f6f7f81dffbf55) by Josef M. Gallmetzer).

### Performance Improvements

- reduce RDF and MSD trajectory setup ([b67b7fc](https://github.com/MolarVerse/PQAnalysis/commit/b67b7fc47e8b7b4cebd0ee4f4a15367bf514e7b0) by Josef M. Gallmetzer).
- reduce CLI startup overhead ([17a2bd2](https://github.com/MolarVerse/PQAnalysis/commit/17a2bd28dca2cfd2957a91ba6663ee116040f00d) by Josef M. Gallmetzer).
- batch exact RDF frames per worker ([2065bb8](https://github.com/MolarVerse/PQAnalysis/commit/2065bb82b45323f1330c72fa58ca826af60b5ef2) by Josef M. Gallmetzer).
- avoid repeated selection parser setup ([d2ac0c9](https://github.com/MolarVerse/PQAnalysis/commit/d2ac0c9a42afbde40b9de8b7f78e04b3125ef921) by Josef M. Gallmetzer).
- parallelize exact RDF frame histograms ([c81b5bb](https://github.com/MolarVerse/PQAnalysis/commit/c81b5bb7bce41bda16df9150cda4f5a361395772) by Josef M. Gallmetzer).
- batch exact MSD position loading ([645c927](https://github.com/MolarVerse/PQAnalysis/commit/645c9270b75fb7f9a2d098df17d353c8d778df1f) by Josef M. Gallmetzer).
- batch exact VACF velocity loading ([3022e26](https://github.com/MolarVerse/PQAnalysis/commit/3022e26ab6536e7cad8bf317efc17573f760a19c) by Josef M. Gallmetzer).
- fuse exact momentum parsing and reduction ([25063f2](https://github.com/MolarVerse/PQAnalysis/commit/25063f2f2016db8ab4f832da804f878525186986) by Josef M. Gallmetzer).
- add bounded trajectory batch parsing ([9e1d8b2](https://github.com/MolarVerse/PQAnalysis/commit/9e1d8b22052c67856b6733279c1f52f465667ac3) by Josef M. Gallmetzer).
- make momentum bitwise-exact with equipartition ([e8ee119](https://github.com/MolarVerse/PQAnalysis/commit/e8ee11941a98c1e5ed52996d1c890a8f1f9c51a2) by Josef M. Gallmetzer).
- make RDF bitwise-exact with legacy RDF ([8aa924c](https://github.com/MolarVerse/PQAnalysis/commit/8aa924cbea4bcb163a18a00c81940fa579bfad58) by Josef M. Gallmetzer).
- make MSD bitwise-exact with Diffcalc ([f78f0bd](https://github.com/MolarVerse/PQAnalysis/commit/f78f0bd7a39e3c4cc3e57012ffd01e7422e15a09) by Josef M. Gallmetzer).
- make VACF bitwise-exact with FreqCalc ([9c1addb](https://github.com/MolarVerse/PQAnalysis/commit/9c1addbf4cec88fe9f1422bc2bc6681b322e21d9) by Josef M. Gallmetzer).
- add direct float64 trajectory parsing ([bb4ea5f](https://github.com/MolarVerse/PQAnalysis/commit/bb4ea5fb3af96d7f390423010d9bc38eb7dc9cfb) by Josef M. Gallmetzer).

### Tests

- cover deferred CLI edge paths ([15aa5a2](https://github.com/MolarVerse/PQAnalysis/commit/15aa5a2e2800accd8fb7521e204cbdac4d2e57ad) by Josef M. Gallmetzer).
- cover batched analysis fallbacks ([4477efd](https://github.com/MolarVerse/PQAnalysis/commit/4477efda54c5ac8cadf2e70864661abce977fec8) by Josef M. Gallmetzer).

## [v1.5.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.5.0) - 2026-08-07

<small>[Compare with v1.4.1](https://github.com/MolarVerse/PQAnalysis/compare/v1.4.1...v1.5.0)</small>

### Features

- make XVG analysis exports reversible ([1b24af6](https://github.com/MolarVerse/PQAnalysis/commit/1b24af62b33511ff999af6ac02992d238b3ce123) by Josef M. Gallmetzer).
- add analysis table exports ([36c80ba](https://github.com/MolarVerse/PQAnalysis/commit/36c80bad0298557406b7b14b8f5e7e4f53391d52) by Josef M. Gallmetzer).

### Bug Fixes

- keep analysis tables readable ([55c9146](https://github.com/MolarVerse/PQAnalysis/commit/55c9146f62993425af950e11380897ea19defd40) by Josef M. Gallmetzer).
- preserve existing output filenames ([ed63dcd](https://github.com/MolarVerse/PQAnalysis/commit/ed63dcdf4520318fff2b12279e42187969ca2d9a) by Josef M. Gallmetzer).
- document analysis output columns ([92b9c25](https://github.com/MolarVerse/PQAnalysis/commit/92b9c25081579a77ac9be940bc1da53418f779f4) by Josef M. Gallmetzer).

### Style

- use Unicode analysis symbols ([27fc148](https://github.com/MolarVerse/PQAnalysis/commit/27fc148696b7cff200a202c48a5bbd3727b3ae7b) by Josef M. Gallmetzer).
- format analysis output headers ([3f98af4](https://github.com/MolarVerse/PQAnalysis/commit/3f98af4fab2f0b7c82e9b2af18e4d7a8c5554875) by Josef M. Gallmetzer).

## [v1.4.1](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.4.1) - 2026-07-30

<small>[Compare with v1.4.0](https://github.com/MolarVerse/PQAnalysis/compare/v1.4.0...v1.4.1)</small>

### Chore

- canonicalize contributor identity ([71dc6af](https://github.com/MolarVerse/PQAnalysis/commit/71dc6af9d9c20c106a877035d053a06f035acf41) by Josef M. Gallmetzer).

### Bug Fixes

- support single-entry PQ info rows (#160) ([ff24cc7](https://github.com/MolarVerse/PQAnalysis/commit/ff24cc7199e651ec913df13dacad434bb68f5fc2) by Josef M. Gallmetzer).

## [v1.4.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.4.0) - 2026-07-22

<small>[Compare with v1.3.0](https://github.com/MolarVerse/PQAnalysis/compare/v1.3.0...v1.4.0)</small>

### Build

- add conda-forge recipe (#152) ([2a7715e](https://github.com/MolarVerse/PQAnalysis/commit/2a7715e5accfe963c492863074fa53609e2d2e30) by Josef M. Gallmetzer).

### Continuous Integration

- update sigstore release action ([f8c15f6](https://github.com/MolarVerse/PQAnalysis/commit/f8c15f6f3e2d99e55c333da38951da3a3f4fa4f7) by Josef M. Gallmetzer).

### Docs

- fix sphinx build warnings (#149) ([ce0861c](https://github.com/MolarVerse/PQAnalysis/commit/ce0861c85cd288eac406716b81a27674c6d495d8) by Josef M. Gallmetzer).

### Features

- add PQ optimizer output reader (#156) ([bd653f9](https://github.com/MolarVerse/PQAnalysis/commit/bd653f9dbd2c8f5b0455ac8e664c20a441931b67) by Josef M. Gallmetzer).
- add MSD, VACF, spectrum and momentum analyses (faster than legacy C) (#153) ([f80bd9c](https://github.com/MolarVerse/PQAnalysis/commit/f80bd9c69595b69fbcf82fd6b091fa17732537e3) by Josef M. Gallmetzer).
- add vibrational analysis workflow (#150) ([58df167](https://github.com/MolarVerse/PQAnalysis/commit/58df167b57b897f8ad643cf7915dfa65e6ab78ba) by Josef M. Gallmetzer).

### Bug Fixes

- skip self pairs in RDF (#151) ([d5637f9](https://github.com/MolarVerse/PQAnalysis/commit/d5637f946b422839556602347416921a216a3217) by Josef M. Gallmetzer).
- support qmcfc input continuation (#148) ([a96859d](https://github.com/MolarVerse/PQAnalysis/commit/a96859decac7c42a290a3b67c6e5aee6bdbd0e38) by Josef M. Gallmetzer).

### Tests

- stabilize linear MSD fit tolerance (#158) ([a9d2922](https://github.com/MolarVerse/PQAnalysis/commit/a9d2922b599eedd49935f7dcd11af8fadef2d64d) by Josef M. Gallmetzer).

## [v1.3.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.3.0) - 2026-06-22

<small>[Compare with v1.2.5](https://github.com/MolarVerse/PQAnalysis/compare/v1.2.5...v1.3.0)</small>

### Continuous Integration

- refresh apt before docs build ([cf48554](https://github.com/MolarVerse/PQAnalysis/commit/cf48554da9212bfb1f9384b70fb5ad36ee6b9812) by Josef M. Gallmetzer).
- align dev with main ([51a1b1d](https://github.com/MolarVerse/PQAnalysis/commit/51a1b1d09151c5eea2e7277a81799e3a3b50e5a2) by Josef M. Gallmetzer).
- standardize pull request workflow (#129) ([dad5494](https://github.com/MolarVerse/PQAnalysis/commit/dad549423917daad5bdd7fe0e6c81f89e2bc1e75) by Josef M. Gallmetzer).
- standardize pull request workflow ([cf62ab4](https://github.com/MolarVerse/PQAnalysis/commit/cf62ab4d18e08471dc63648609f665f97b018cb9) by Josef M. Gallmetzer).

### Features

- add extxyz output profiles ([1c1bc0d](https://github.com/MolarVerse/PQAnalysis/commit/1c1bc0dbc49f3ae8b6013601fc3eb40fc1f17cd4) by Josef M. Gallmetzer).
- infer moltypes for xyz2rst (#141) ([709047f](https://github.com/MolarVerse/PQAnalysis/commit/709047fb7877edea4fddaa42d9f28dfe4e685ce5) by Josef M. Gallmetzer).
- convert pq trajectories to extxyz (#139) ([27f58ea](https://github.com/MolarVerse/PQAnalysis/commit/27f58eab2be40ba708e989f7a3375e1bc1b5bc84) by Josef M. Gallmetzer).
- read extended xyz trajectories (#138) ([bd7e4ae](https://github.com/MolarVerse/PQAnalysis/commit/bd7e4aeb8af2768576b4cfed2a3fe0bdcf9f9e45) by Josef M. Gallmetzer).
- continue inputs with unnumbered starts (#137) ([c1b7e14](https://github.com/MolarVerse/PQAnalysis/commit/c1b7e149326d0b8575bfa91cee175f642fbf83a1) by Josef M. Gallmetzer).
- add box file reader (#136) ([1bcfc69](https://github.com/MolarVerse/PQAnalysis/commit/1bcfc69792a78f3b4fcab2d56154484f27cb1201) by Josef M. Gallmetzer).
- add simulation time utility (#135) ([15b0b4b](https://github.com/MolarVerse/PQAnalysis/commit/15b0b4be42ab48ea5c40dc588c216bacfd0a4128) by Josef M. Gallmetzer).
- support multiple energy files (#132) ([f6d49c5](https://github.com/MolarVerse/PQAnalysis/commit/f6d49c5cdf125976879a6aa399031fb6af7e82a0) by Josef M. Gallmetzer).
- infer rdf topology files (#131) ([dfa4b8a](https://github.com/MolarVerse/PQAnalysis/commit/dfa4b8a7fd91d85f9a83873718638728f741562a) by Josef M. Gallmetzer).

### Bug Fixes

- preserve atom label case in gen conversions (#133) ([0a95159](https://github.com/MolarVerse/PQAnalysis/commit/0a951591732a6c337a536ecb5512fea353cf3344) by Josef M. Gallmetzer).
- resolve rdf input handling (#114) ([4898f8f](https://github.com/MolarVerse/PQAnalysis/commit/4898f8fef9a11fd2ad62c98510354f0c06c17161) by Stefanie Kröll).

### Code Refactoring

- split trajectory frame reader (#127) ([ff5d156](https://github.com/MolarVerse/PQAnalysis/commit/ff5d156b0f9002a9e1221765a8aa9bb7354960a6) by Josef M. Gallmetzer).

### Tests

- cover release type-checking output (#140) ([272d315](https://github.com/MolarVerse/PQAnalysis/commit/272d315a7fcf8b51ad1e159c68fb136fee9d2e48) by Josef M. Gallmetzer).

## [v1.2.5](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.2.5) - 2025-02-12

<small>[Compare with v1.2.4](https://github.com/MolarVerse/PQAnalysis/compare/v1.2.4...v1.2.5)</small>

## [v1.2.4](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.2.4) - 2025-02-12

<small>[Compare with v1.2.3](https://github.com/MolarVerse/PQAnalysis/compare/v1.2.3...v1.2.4)</small>

## [v1.2.3](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.2.3) - 2025-02-12

<small>[Compare with v1.2.2](https://github.com/MolarVerse/PQAnalysis/compare/v1.2.2...v1.2.3)</small>

### Docs

- deleted no-box from output docs ([75eaea6](https://github.com/MolarVerse/PQAnalysis/commit/75eaea696a6c7749ed4c77613c5486afa64a5d5d) by Josef M. Gallmetzer).

### Features

- add randomization option for atom positions in xyz2rst conversion ([1a1ddc5](https://github.com/MolarVerse/PQAnalysis/commit/1a1ddc5a4e5cd92e54a7d31f37175beced726d57) by Josef M. Gallmetzer).
- add xyz2rst conversion functionality and related tests ([598473f](https://github.com/MolarVerse/PQAnalysis/commit/598473f778f4d8bc5cbbd22de43d64f2ea1d7a23) by Josef M. Gallmetzer).
- add API function to write restart files with specified format and mode ([184061e](https://github.com/MolarVerse/PQAnalysis/commit/184061ed0d51e01bd6de8d04bf8c441e900e6cf2) by Josef M. Gallmetzer).

### Bug Fixes

- update restart writer to conditionally include velocities and forces in output ([bd841d9](https://github.com/MolarVerse/PQAnalysis/commit/bd841d9999b44a6b183e0ccabc5be718038ef3f5) by Josef M. Gallmetzer).
- prevent adding box line for vacuum cells in restart file writer ([5f72088](https://github.com/MolarVerse/PQAnalysis/commit/5f72088c4179d6d68d7b62fa2fc4eccc8d31c0af) by Josef M. Gallmetzer).

### Tests

- add test for XYZ2RstCLI program name ([e7ee687](https://github.com/MolarVerse/PQAnalysis/commit/e7ee687425532e264d47526939c19839c4d9e868) by Josef M. Gallmetzer).
- add test for xyz2rst conversion with no box data ([119cd75](https://github.com/MolarVerse/PQAnalysis/commit/119cd75829abe883b1bde55982d03975337bade4) by Josef M. Gallmetzer).

## [v1.2.2](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.2.2) - 2025-01-07

<small>[Compare with v1.2.1](https://github.com/MolarVerse/PQAnalysis/compare/v1.2.1...v1.2.2)</small>

### Bug Fixes

- pin setuptools to version 70.0.0 so that pytest.sh works ([1b191f8](https://github.com/MolarVerse/PQAnalysis/commit/1b191f85f70d6f1b1eff0e79b600fba454527cc4) by Josef M. Gallmetzer).
- update setuptools dependency to latest version ([d52e3b1](https://github.com/MolarVerse/PQAnalysis/commit/d52e3b16475a5cb8a48dab4fd51f79987d0b25f7) by Josef M. Gallmetzer).
- Replace np.in1d with np.isin for improved index matching ([cfb5391](https://github.com/MolarVerse/PQAnalysis/commit/cfb5391f76fd7fee0d31b32c8f0b6d4d41455036) by Josef M. Gallmetzer).
- Disable iteration over AtomicSystem object ([bfb0365](https://github.com/MolarVerse/PQAnalysis/commit/bfb03650c9d902569b20409bae534b4a3fc3189f) by Josef M. Gallmetzer).

## [v1.2.1](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.2.1) - 2024-08-19

<small>[Compare with v1.1.2](https://github.com/MolarVerse/PQAnalysis/compare/v1.1.2...v1.2.1)</small>

### Continuous Integration

- changelog creation for release notes refactored - hopefully working now ([66c8d81](https://github.com/MolarVerse/PQAnalysis/commit/66c8d81326284f56bb691e4ca93715a2a0feb925) by 97gamjak).
- release.yml refactored to not upload wheels due to cython build ([0f42fe5](https://github.com/MolarVerse/PQAnalysis/commit/0f42fe56a45dc9523b6fa10df7052d036e1f6cdb) by 97gamjak).
- docs deployment should now work - cleaned up ([b7b318c](https://github.com/MolarVerse/PQAnalysis/commit/b7b318cac046df71d3311ea8fa9277bcea89cf71) by 97gamjak).
- release deployment should work now with cython ([824fbfe](https://github.com/MolarVerse/PQAnalysis/commit/824fbfe68348496c31b34236cb40b2050a3c1ba1) by 97gamjak).
- docs deployment fix to wotk now with cython ([a91d409](https://github.com/MolarVerse/PQAnalysis/commit/a91d40920d7e1d7306f8827eaa24e18c57c6edee) by 97gamjak).
- added optional dependency of setuptools to [test] ([93f92de](https://github.com/MolarVerse/PQAnalysis/commit/93f92dedc45f1966ba81a889541160b13365834f) by Jakob Gamper).

### Bug Fixes

- small bugfix in release.yml ([2283160](https://github.com/MolarVerse/PQAnalysis/commit/22831600199e05e9ebbad3df339b9e52e37d216c) by Jakob Gamper).

### Performance Improvements

- Improved performance of reading a trajectory ([d929e0b](https://github.com/MolarVerse/PQAnalysis/commit/d929e0b4616632c7a1a00dd0bba659262f1a3be1) by Jakob Gamper).

### Tests

- fixed pytest.sh ([64967cc](https://github.com/MolarVerse/PQAnalysis/commit/64967ccb5bd78929ea3b27835bf7d8fe8d4bf771) by Jakob Gamper).
- pytest.sh updated to work with cython files ([9950f34](https://github.com/MolarVerse/PQAnalysis/commit/9950f34c9164d47349a5d5dd158bbc04506f2e45) by Jakob Gamper).

## [v1.1.2](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.1.2) - 2024-06-07

<small>[Compare with v1.1.1](https://github.com/MolarVerse/PQAnalysis/compare/v1.1.1...v1.1.2)</small>

### Continuous Integration

- updated release.yml ([6d51565](https://github.com/MolarVerse/PQAnalysis/commit/6d515650ddc42a7ad6e91bd364c4540dc39697b3) by Jakob Gamper).

## [v1.1.1](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.1.1) - 2024-06-05

<small>[Compare with v1.0.12](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.12...v1.1.1)</small>

### Docs

- Add logo to README.md ([a9aef5c](https://github.com/MolarVerse/PQAnalysis/commit/a9aef5c7afaf9a385c12f477d8b3aba66c41b7bb) by Josef M. Gallmetzer).

### Features

- Added possibility to import directly from PQAnalysis.topology.bonded_topology ([75de1a7](https://github.com/MolarVerse/PQAnalysis/commit/75de1a79eec3837cb3a89871d1ee48acf0399da3) by Jakob Gamper).
- merging topologies keeps now comments of data line to be more consistent with input topologies ([d224e78](https://github.com/MolarVerse/PQAnalysis/commit/d224e789f2e82993a136c585c84cf019670bfe44) by Jakob Gamper).
- added utils function to check if line is a comment_line ([9852e33](https://github.com/MolarVerse/PQAnalysis/commit/9852e33dcda8042d0e3aef7ec726ef2f859ee6fe) by Jakob Gamper).

### Bug Fixes

- read_trajectory with constant topology did actually not use a constant topology approach ([ef1c5db](https://github.com/MolarVerse/PQAnalysis/commit/ef1c5dba3752f9308685e2ce57cb017e54e719e1) by Jakob Gamper).
- added missing linker output for linker bonds, angles, ... ([ad47473](https://github.com/MolarVerse/PQAnalysis/commit/ad47473f1e0f25374fc526eeb9e747108a9dc6a0) by Jakob Gamper).
- included possibility to write topology to stdout ([3ea89c3](https://github.com/MolarVerse/PQAnalysis/commit/3ea89c3213ef88b8d9462166e9de60147772928b) by Jakob Gamper).

### Tests

- added some unit tests for TopologyFileWriter ([65891fa](https://github.com/MolarVerse/PQAnalysis/commit/65891fa2138861024fbb2589cde061313187e7ee) by Jakob Gamper).
- first integration tests of add_molecules added ([bc9e694](https://github.com/MolarVerse/PQAnalysis/commit/bc9e694dc6e48dd31fb9cf1973354356904c53ae) by Jakob Gamper).
- added constant seed strategy for executing tests ([b6a14b7](https://github.com/MolarVerse/PQAnalysis/commit/b6a14b72e5a014b17047268da7a117e13e413a2a) by Jakob Gamper).
- added basic structure for integration tests ([729334e](https://github.com/MolarVerse/PQAnalysis/commit/729334e3b647f40937e17572effa79aec1a726c8) by Jakob Gamper).


## [v1.0.12](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.12) - 2024-06-01

<small>[Compare with v1.0.11](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.11...v1.0.12)</small>

### Continuous Integration

- cleaned up release.yml for changelog writing ([f9435b4](https://github.com/MolarVerse/PQAnalysis/commit/f9435b4dcc316e12e5f0a40a21510bb72fc1cc8d) by Jakob Gamper).

## [v1.0.11](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.11) - 2024-06-01

<small>[Compare with v1.0.10](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.10...v1.0.11)</small>

## [v1.0.10](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.10) - 2024-05-31

<small>[Compare with v1.0.9](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.9...v1.0.10)</small>

### Bug Fixes

- logger now working again also for cli tools ([e101a7b](https://github.com/MolarVerse/PQAnalysis/commit/e101a7b7d44e1ac41de1ee33c3058a22960ad33b) by Jakob Gamper).

## [v1.0.9](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.9) - 2024-05-31

<small>[Compare with v1.0.7](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.7...v1.0.9)</small>

### Code Refactoring

- Update release workflow to include PyPI publishing on tag pushes ([5233a6c](https://github.com/MolarVerse/PQAnalysis/commit/5233a6c6056099efa275493fc38cf986981d511c) by Jakob Gamper).
- Update release workflow to include CHANGELOG.md generation and commit ([b52c958](https://github.com/MolarVerse/PQAnalysis/commit/b52c958a10c8346022173d2ad989a7401d16f8aa) by Jakob Gamper).
- Update release workflow to include permissions and branch filtering ([ccfe903](https://github.com/MolarVerse/PQAnalysis/commit/ccfe903571a50f5cc6a2d1a693185c00c5b03810) by Jakob Gamper).
- Update release workflow to include CHANGELOG.md generation and commit [skip ci] ([1e81a5f](https://github.com/MolarVerse/PQAnalysis/commit/1e81a5f751e633a2d2ee50075104548580098839) by Jakob Gamper).

## [v1.0.7](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.7) - 2024-05-31

<small>[Compare with v1.0.6](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.6...v1.0.7)</small>

## [v1.0.6](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.6) - 2024-05-30

<small>[Compare with v1.0.5](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.5...v1.0.6)</small>

### Features

- Use vectorized allclose function for element-wise comparison of arrays in Cell class ([6e98813](https://github.com/MolarVerse/PQAnalysis/commit/6e9881395f00749d06e8e295b1f6d62c4161908d) by Josef M. Gallmetzer).
- Update isclose method to accept any object for comparison ([28b3bee](https://github.com/MolarVerse/PQAnalysis/commit/28b3bee6b202a7da2f3c90b0f8ec305c3fbbf8c7) by Jakob Gamper).
- Add pytest marker for utils module tests ([1100b4d](https://github.com/MolarVerse/PQAnalysis/commit/1100b4d00442285d4fb76eff5bd3ffc81792bbf2) by Jakob Gamper).
- Add vectorized allclose function for element-wise comparison of numpy arrays ([b70f7ef](https://github.com/MolarVerse/PQAnalysis/commit/b70f7efe0888140a1b8524d848eda0bb77d4ed2a) by Jakob Gamper).
- Add isclose method to Trajectory class for comparing trajectories ([22b5ff2](https://github.com/MolarVerse/PQAnalysis/commit/22b5ff2b8381f993291226a048bc632f98934069) by Josef M. Galletzer).
- Add functionality to add line comments to the topology ([041a5fc](https://github.com/MolarVerse/PQAnalysis/commit/041a5fcb0674c8aaa35d4d459cf5f080426b916e) by Jakob Gamper).

### Code Refactoring

- Update .github/workflows/pylint.yml to include .github/.pylint_cache in the commit ([15a5cfc](https://github.com/MolarVerse/PQAnalysis/commit/15a5cfcb7c65d717b4544e185158af76ae0220a9) by Jakob Gamper).
- Update isclose method to use smaller default tolerances for element-wise comparison ([48668aa](https://github.com/MolarVerse/PQAnalysis/commit/48668aa3f9783e675c248d4e9b8bfbd24f68469e) by Josef M. Gallmetzer).
- Update Trajectory class to use vectorized allclose function for element-wise comparison of arrays ([f9fa8c8](https://github.com/MolarVerse/PQAnalysis/commit/f9fa8c83e2c0a876d632aa59d8f4eb57b6a9587d) by Josef M. Gallmetzer).
- Use vectorized allclose function for element-wise comparison of arrays ([84608c4](https://github.com/MolarVerse/PQAnalysis/commit/84608c4421004c9476b559fd6265d3498ff7e3e9) by Josef M. Gallmetzer).

## [v1.0.5](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.5) - 2024-05-26

<small>[Compare with v1.0.4](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.4...v1.0.5)</small>

## [v1.0.4](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.4) - 2024-05-25

<small>[Compare with v1.0.3](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.3...v1.0.4)</small>

## [v1.0.3](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.3) - 2024-05-23

<small>[Compare with v1.0.2](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.2...v1.0.3)</small>

### Features

- Add benchmark for reading trajectories with different frame counts ([ec82fd6](https://github.com/MolarVerse/PQAnalysis/commit/ec82fd680dc0b6da8420ffff0df0834a935aad3a) by Josef M. Galletzer).

## [v1.0.2](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.2) - 2024-05-13

<small>[Compare with v1.0.1](https://github.com/MolarVerse/PQAnalysis/compare/v1.0.1...v1.0.2)</small>

## [v1.0.1](https://github.com/MolarVerse/PQAnalysis/releases/tag/v1.0.1) - 2024-05-13

<small>[Compare with v0.5.2](https://github.com/MolarVerse/PQAnalysis/compare/v0.5.2...v1.0.1)</small>

### Features

- Refactor TrajectoryReader window generator and test final ([7c36182](https://github.com/MolarVerse/PQAnalysis/commit/7c3618258e55103af2127d82bef31d1808f0619a) by Josef M. Gallmetzer).
- Improve error handling in TrajectoryReader class with tests (not complete) ([4f93e9a](https://github.com/MolarVerse/PQAnalysis/commit/4f93e9a72d967eeb50aaad6b6ef8ff359107b832) by Josef M. Gallmetzer).
- Add pop method to Trajectory class ([1a82dc3](https://github.com/MolarVerse/PQAnalysis/commit/1a82dc3b1c7d199d5ae1d08a10694f2ce654e1ee) by Josef M. Gallmetzer).
- Update Trajectory Reader class to include a window generator ([6de6d9d](https://github.com/MolarVerse/PQAnalysis/commit/6de6d9dba052f0fa960ee88af74481f6436fa560) by Josef M. Gallmetzer).
- add window_generator method to TrajectoryReader class ([95d0191](https://github.com/MolarVerse/PQAnalysis/commit/95d01910a038b802f3d262320508153556808ef3) by Josef M. Gallmetzer).
- Add custom_exception attribute to log records in CustomLogger class ([a0c9ce7](https://github.com/MolarVerse/PQAnalysis/commit/a0c9ce72ce524819734d01fbbc28dba14bac87c8) by Josef M. Gallmetzer).
- Update Trajectory class window method documentation ([5206384](https://github.com/MolarVerse/PQAnalysis/commit/5206384d111ca02e1a9cd568f5d03513036b40b4) by Josef M. Gallmetzer).
- Refactor window method in Trajectory class and adjusted the tests ([628e6bb](https://github.com/MolarVerse/PQAnalysis/commit/628e6bb808094ed9a2dffe1e7e8325a26eebba17) by Josef M. Galletzer).
- add window method to Trajectory class ([84bc46c](https://github.com/MolarVerse/PQAnalysis/commit/84bc46c34d981b22b1928e5a84867556e5293e11) by Josef M. Galletzer).

### Code Refactoring

- Initialize length_of_traj to 0 in TrajectoryReader constructor and tested file change ([f5834e1](https://github.com/MolarVerse/PQAnalysis/commit/f5834e19e13294712fc5747e4fbbefe798cb5831) by Josef M. Galletzer).

## [v0.5.2](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.5.2) - 2023-12-09

<small>[Compare with v0.5.1](https://github.com/MolarVerse/PQAnalysis/compare/v0.5.1...v0.5.2)</small>

## [v0.5.1](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.5.1) - 2023-11-28

<small>[Compare with v0.5.0](https://github.com/MolarVerse/PQAnalysis/compare/v0.5.0...v0.5.1)</small>

## [v0.5.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.5.0) - 2023-11-28

<small>[Compare with v0.4.0](https://github.com/MolarVerse/PQAnalysis/compare/v0.4.0...v0.5.0)</small>

## [v0.4.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.4.0) - 2023-11-12

<small>[Compare with v0.3.2](https://github.com/MolarVerse/PQAnalysis/compare/v0.3.2...v0.4.0)</small>

## [v0.3.2](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.3.2) - 2023-11-10

<small>[Compare with v0.3.1](https://github.com/MolarVerse/PQAnalysis/compare/v0.3.1...v0.3.2)</small>

## [v0.3.1](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.3.1) - 2023-11-09

<small>[Compare with v0.3.0](https://github.com/MolarVerse/PQAnalysis/compare/v0.3.0...v0.3.1)</small>

## [v0.3.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.3.0) - 2023-11-09

<small>[Compare with v0.2.0](https://github.com/MolarVerse/PQAnalysis/compare/v0.2.0...v0.3.0)</small>

## [v0.2.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.2.0) - 2023-10-31

<small>[Compare with v0.1.0](https://github.com/MolarVerse/PQAnalysis/compare/v0.1.0...v0.2.0)</small>

## [v0.1.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.1.0) - 2023-10-24

<small>[Compare with v0.0.0](https://github.com/MolarVerse/PQAnalysis/compare/v0.0.0...v0.1.0)</small>

## [v0.0.0](https://github.com/MolarVerse/PQAnalysis/releases/tag/v0.0.0) - 2023-10-23

<small>[Compare with first commit](https://github.com/MolarVerse/PQAnalysis/compare/e5b4d04ce4e5a3c6e910f027a1f443cb0fc1fb39...v0.0.0)</small>
