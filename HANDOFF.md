# Hand-off: edge-emitting laser simulator

For the Claude that continues this in its own project. Danny (GitHub `dfeezell`) asked on 2026-12-23 for an edge-emitter
simulator, separate from GAMMA-VCSEL, that reuses its laser physics, gain curves and materials. Leave the GAMMA-VCSEL
repository unchanged; read it for reference (https://github.com/dfeezell/GAMMA-VCSEL, this code is from commit 4796410).

## First steps in the new project

1. Danny brings two files: this one and `edge-emitter-starter.zip`. If the zip is missing, ask for it: it holds the code this document describes.
2. Put the contents of the zip's `edge-emitter-starter/` folder at the top level of the repository attached to this project, which starts empty. Run
   `pytest` (23 tests), then commit to the main branch once Danny has confirmed that he wants the code there.
3. Save the working rules below, the goals and Danny's answers to the project's memory. The memory of the VCSEL project is not visible here.
4. GAMMA-VCSEL is a public repository, so its interface files can be read from GitHub without attaching it.
5. The papers named below were uploaded to the VCSEL project and are not available here. Ask Danny for the ones you need: Coldren, Corzine and
   Masanovic, Ch. 4 and 5; Casey 1978; Piprek 2017.
6. Ask Danny the first questions at the end of this file before building the interface.

## Danny's working rules, from the VCSEL project

- Defaults are the most physically accurate method. Simpler conventions are optional and off.
- Ask before changing a physics model. Tell Danny when there is a decision to make.
- Add physics step by step, each feature self-contained, so Danny can debug it.
- Use Coldren's definitions and names (J = η_i I / A is the current reaching the wells). Give a quantity that is defined
  differently its own name.
- Templates follow published devices, use the published numbers and cite the source. Materials cite their references.
- Proper subscripts and superscripts everywhere in the tool. In chat, Unicode ones or plain words, never HTML tags.
- In a plot, one data set is one color (line and markers alike). Plots and legends never overlap, at any browser zoom.
- North American spelling. Straightforward names. One-click plot export and CSV for everything. Professional, high-resolution look.
- Danny does not work with pull requests: do not ask for a review or a merge, report the result.

## What has been checked

`pytest` covers: symmetric slab against the exact characteristic equation (TE and TM, 1e-11 in n_eff; TE confinement factor
1e-9), TE modal gain = (n_a/n_eff) × overlap, leakage = outward flux, Coldren Table 5.1 in-plane laser (g_th, N_th,
J_th, I_th, τ_p, f_R, K), Coldren Example 4.7 (24 mA), and spot values of the ported materials.

See the README for the later checks. Nothing here handles gratings, current flow or heat.

## Traps when reusing VCSEL parts

1. **Index models must not be mixed in a nitride waveguide.** At 450 nm GaN is 2.4869 (Barker, key `GaN`), 2.4296
   (`GaN_Miyoshi`) and 2.4509 (`AlGaN` or `InGaN` with x = 0). GaN to Al0.08Ga0.92N in one model is only 0.036, the same size as the
   Barker-to-Alam offset. A VCSEL barely notices; an edge emitter's confinement is set by it. Use x = 0 of the alloy
   model for GaN, or build one consistent set. InP versus InGaAsP y = 0 differs by 0.004 at 1550 nm.
2. **Above-gap k.** Afromowitz-type models (AlGaAs, InGaAsP) give absorption in the wells. `fabry_perot.py` drops it for active layers,
   because the gain curve already describes it. Barriers and waveguides keep it. `AlGaAs_Gehrsitz` is undefined above the gap.
3. **Substrate leakage.** Nitride lasers on GaN often have no mode bound against the substrate; `slab.py` finds the leaky mode and
   reports `leaky`. A mode found this way depends on the layer next to the substrate being the cladding.
4. **Polarization.** Nitride indices are ordinary-ray and the electron absorption is for E perpendicular to c. That is right for
   TE on c-plane. TM, and m-plane or semipolar lasers, need the extraordinary index and birefringence (not in the database).
5. **Group index.** The VCSEL tool sets n_g = n in the active layers because the model dispersion at the band edge is unphysical.
   Here n_g comes from n_eff(λ) with the full model dispersion, so near-gap wells can distort it. Fixed-index layers give no material
   dispersion, so n_g is then too low (2.53 for the example file). Mode spacing and τ_p depend on it.
6. **Confinement factor.** `gamma` is modal gain per material gain; `overlap_active` is the plain textbook overlap.
   Say which one a paper uses before comparing.

## Example file

`examples/gan_405nm_kawaguchi2016.eel.json`: layers, thicknesses, indices, stripe and facets from Piprek, Opt. Quantum Electron.
49, 329 (2017), Table 1. The table does not give the substrate, the exact wavelength (the papers say blue-violet) or η_i; the file assumes
GaN with n = 2.528, 405 nm and 0.8. As entered the model gives 7.3 cm⁻¹ of substrate leakage, more than the 2.5 cm⁻¹ of internal loss
the paper reports, and 0.03 cm⁻¹ if the n-cladding were 2 µm. So it is a solver example, not a validation, until the
substrate side is known. Ask Danny for the original paper (Kawaguchi et al., Proc. SPIE 9748, 974818 (2016)).

## Status, 2026-12-24

Stage 1 is done and stage 2's ridge and buried heterostructure are in `eel_sim/ridge.py` and `fem2d.py`: full-vector finite elements with an own numpy solver, so SciPy is not
needed. The effective-index method only sets where the solver starts. A measured ridge laser (Redaelli) and a buried one (Tsang) are templates. The far field is in `farfield.py`, heat flow and p-side down mounting in `heat.py`.
DFB lasers (stage 5c) are in `grating.py`, as one grating along the whole cavity, kept in `cavity["grating"]` and not yet as sections.
DBR lasers (5b, 5d) are in `dbr.py`, kept in `cavity["dbr"]`; `Dbr.side` takes any chain of pieces outside the gain section, so sampled gratings (5e, `sf`, `sr`) are pieces in it. The two-mirror map keeps r1 and r2 of every index change on one grid of k (`Dbr.points`), so each point costs only the search for modes. Next: modulator sections.
Absorption by the carriers in the wells is an option (`gain.well_carriers`), off by default. The review of the 1D version is in README, "How far to trust the one-dimensional results".

## Where it is going

Danny, 2026-12-23: "I want the EEL simulator to ultimately be able to tdo 2D profiles (ridge lasers, buried heterostructures,
etc.). Also, if we can work in grating lasers such as DFB, DBR, and SGDBR that would be nice." So 2D cross-sections are a
goal and gratings are wanted if they fit.

Danny, 2026-12-23: "Also, can we make a plan to incorporate a passive section and/or modulator section. If it can handle basic
photonic integrated circuit design that would be nice." This is planned in stages 5 to 7.

Proposed data model, to settle before the interface is built, because the file format and the stack builder depend on it:

- **Cross-section:** lateral regions from left to right, each with a width and its own layer stack (ridge: etched, ridge, etched; buried
  heterostructure: regrown, mesa, regrown). A broad-area laser is one region, which is what the starter code solves.
- **Along the axis:** sections with a length, a role (gain, passive, phase, modulator, grating) and a cross-section. A Fabry-Perot laser is one section.
  A DFB is one grating section. A DBR laser is gain, phase and mirror sections. An SGDBR has a sampled-grating mirror at each end.
- **Circuit:** a network of components joined at ports. Every section or component gives a scattering matrix (S-matrix) at each wavelength, and
  one solver connects them. A laser is the simplest network, a line of sections, so stage 5 should be written with S-matrices from the
  start and stage 7 then adds components, not a new solver.

The starter `Structure` holds one stack and a `cavity` dictionary. It would become the stack of one region.

## Stages

1. **1D tool.** Web interface around this engine: stack builder, field and index plot, results, materials, gain and current. File format as above.
2. **2D cross-section, ridge and buried heterostructure.**
   a. Effective-index method: solve each region with `slab.py`, then the lateral slab. Lateral modes, single-mode width, lateral confinement.
   b. 2D finite-difference mode solver, as the accurate default. The effective-index method is only approximate for deep-etched
      ridges and small buried cores. Start semi-vectorial, then full-vector. Needs a sparse eigenvalue solver; the engine uses only numpy
      today, so decide between SciPy in the browser (check the download size) and an own solver.
   c. Checks: a and b agree for shallow ridges and separable cases, then a published ridge and a published buried heterostructure.
3. **Facets and far field.** Vertical and lateral far field from the 2D mode; facet reflectance of the confined mode; coated facets.
4. **L–I and design sweeps.** Threshold and efficiency versus length (η_i and α_i extraction), number of wells re-solved, temperature (T₀, T₁).
5. **Sections along the axis: passive sections and gratings.** Needs stages 1 and 2, because κ and the section-to-section coupling come from
   the solved modes.
   a. One S-matrix solver along the axis: section by section, threshold modes from the round-trip condition.
   b. Passive section: its own cross-section, loss and index, with the coupling loss and reflection at the active-passive joint from the overlap
      of the two modes. The integration method decides the passive stack: offset wells etched away, butt-joint regrowth, or
      intermixed wells (shifted band edge). First result: threshold and efficiency versus passive length.
   c. DFB: uniform and quarter-wave shifted, with facet reflections and their phase. Threshold gain, stopband, mode discrimination.
   d. DBR: grating mirror reflectance and penetration depth, phase section, mode selection, tuning by index change.
   e. SGDBR: sampled-grating combs with different peak spacings, supermodes, and Vernier tuning maps versus the two mirror currents and the phase
      section. Needs index and loss versus carrier density or current in the passive sections, which is not in the ported code.
   Checks: coupled-mode closed forms first (uniform grating reflectance, DFB threshold), then published devices.
6. **Modulator section.** [Done in `eam.py`: a-c with a Franz-Keldysh model for bulk layers or a measured table. Open: Stark model for wells, reflection back into the laser.]
   a. Electro-absorption modulator: absorption versus voltage from the user's measured or published curves first, then a quantum-confined Stark
      model. Extinction ratio, insertion loss, chirp, and the choice of length.
   b. Phase modulator and Mach-Zehnder modulator: index change versus voltage or current, V_π, extinction.
   c. Bandwidth from the section's capacitance and resistance (lumped). Traveling-wave electrodes are out of scope at first.
   d. Laser with integrated modulator: residual reflection from the modulator back into the laser.
   Data gap: the database has no electro-absorption or electro-optic coefficients. Each needs a cited source per material.
7. **Basic photonic integrated circuits.** [Done in `pic.py` and `lateral.py`, Circuit tab. Open: amplifier saturation, reflections at joints, light returning into the laser.] Components with S-matrices: straight and curved waveguides, directional coupler, multimode-interference
   splitter, amplifier, modulator, grating mirror, ring, photodetector. The user connects them in a schematic; results are spectra, power along the path
   and total loss. Bends need the 2D solver in bent coordinates; splitters need mode propagation along the axis.
   Limits to keep: circuit level, steady state, one wavelength at a time. No mask layout, no 3D field simulation, no time-domain signals.
8. **Carriers and heat.** Drift-diffusion, leakage, self-heating, and with them a calculated lateral current spreading (the ridge has it as an entered width). A different class
   of physics; decide later. Until then the lateral gain profile is set by the user (uniform under the stripe).

## Reuse from the GAMMA-VCSEL interface

| File | Reuse |
|---|---|
| `web/stackviz.js`, `web/editor.js` | Stack diagram with drag and drop, layer editor. Remove DBR and aperture parts |
| `web/app.js` | Pyodide start-up, undo, file save and open, Materials tab, plot wrapper with subscripts and zoom-safe legends. Take in pieces; DBR, reflectance and cavity parts do not apply |
| `web/active.js` | Gain and current tab. Replace aperture diameter by stripe width and length |
| `web/sweep.js` | Sweeps. New parameters and outputs |
| `web/app.css`, `tests/browser/` | Look and browser tests |
| `vcsel_sim/tmm.py` | Coated facets (normal incidence) |
| `vcsel_sim/export.py`, `api.py` | Pattern for CSV export and the JSON bridge |
| `vcsel_sim/eme.py` | Method reference for mode expansion at a facet or grating. It is written for a cylinder, so rewrite |

Change the localStorage keys (`vcsel-design`, `vcsel-sim-opts-v2`) and the file-picker id: both tools would share one github.io origin and
overwrite each other's saved design.

Not needed: `laser.py`, `cavity.py`, `aperture.py`, `bessel.py`, `retarget.py`, `measured.py`, `vecsel.py`, `abcd.py`, `vrt.py`,
`vrt_write.py`, DBR design.

## Benchmarks to look for next

- Coldren Table 5.1 and Example 4.7: done.
- Casey, J. Appl. Phys. 49, 3684 (1978): GaAs/AlGaAs double heterostructures, confinement factor (Fig. 1) and threshold versus thickness.
- The m-plane InGaN gain curve (`ingan_25A_farrell`) was measured on ridge lasers from Danny's own work; that device would make a good template.
- One published device per material system (GaAs, InP, GaN) with a full layer table, far field and α_i, η_i from a length study.

## Questions for Danny

The first three shape the first version. Recommended answers are in brackets; none has been confirmed.

1. Which material system and device come first? [InP if passive sections, SGDBR and circuits matter most: published devices of that kind are mostly
   InP-based, and the database already has InP indices and gain curves. GaN if his own nitride ridge lasers matter most; that
   needs question 5 settled first]
2. Research, teaching or both? [both, as with GAMMA-VCSEL]
3. For 2D, ridge first and then buried heterostructure? [yes, both use the same solver]
4. Confinement factor shown as Γ: modal gain per material gain, or the plain overlap? [modal gain, with the overlap next to it]
5. Which GaN/AlGaN/InGaN index set? [one consistent model for all three; choose it with Danny]
6. Tool name, and is a public site on GitHub Pages wanted?
7. Which active-passive integration method matters most: offset wells, butt-joint regrowth or intermixing? [offset wells, the simplest stack]
8. Which modulator first: electro-absorption or Mach-Zehnder? [electro-absorption, a single section in line with the laser]
9. Which circuit should stage 7 be able to design? One concrete example sets the scope.
10. Which published DFB, DBR and SGDBR devices should the grating stage reproduce? Not needed until stage 5.
