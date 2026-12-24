# GAMMA-EEL

Design tool for edge-emitting lasers, the companion of [GAMMA-VCSEL](https://github.com/dfeezell/GAMMA-VCSEL). The physics is Python
(`eel_sim`, only numpy) and runs in the browser through Pyodide. InP-based lasers come first.

**This version** solves one layer stack in a Fabry-Perot cavity, and the two-dimensional mode of a ridge or buried heterostructure etched into it: TE and TM modes with loss, gain and substrate leakage,
confinement factor, far field, heat flow for p-side up or p-side down mounting, losses by layer, threshold gain, efficiency, threshold current from a gain curve, output power and a first-order
modulation estimate. A distributed-feedback (DFB) grating can fill the cavity, or a phase section and grating mirrors can be added (DBR laser), with sampled gratings if wanted (SGDBR laser). An electroabsorption or Mach-Zehnder modulator can follow the laser, and a circuit tab joins lasers, waveguides, couplers, rings and modulators. Current flow is not solved yet.
`HANDOFF.md` is the original plan, with the stages that follow.

## Run it

- One file: `python build_single.py` writes `GAMMA-EEL.html`; open it with a double click. The first start needs an internet connection
  (Plotly, Pyodide and numpy load from cdn.jsdelivr.net).
- From the repository: `python -m http.server`, then open <http://localhost:8000>.

## Layout

| Path | What it is |
|---|---|
| `eel_sim/slab.py` | Modes of the stack: exact transfer matrices, complex n_eff |
| `eel_sim/farfield.py` | Vertical and lateral far field, beam widths |
| `eel_sim/heat.py` | Heat flow in the cross-section, thermal conductivities, output power with self-heating |
| `eel_sim/grating.py` | DFB lasers: coupling coefficient, modes, side-mode suppression, facet phases |
| `eel_sim/dbr.py` | DBR and SGDBR lasers: passive sections, joints, grating mirrors, modes, tuning |
| `eel_sim/eam.py` | Electroabsorption and Mach-Zehnder modulators behind the laser: absorption, chirp, bandwidth |
| `eel_sim/lateral.py` | Etched waveguides for circuits: straight, bent, directional coupler, multimode-interference splitter |
| `eel_sim/pic.py` | Photonic circuits: parts joined at their ports, spectra, power budget, sweeps |
| `eel_sim/ridge.py` | Ridge cross-section: geometry, mesh, choice of mode, threshold |
| `eel_sim/fem2d.py` | Full-vector finite-element modes of a cross-section, with its own direct solver (numpy only) |
| `eel_sim/fabry_perot.py` | Threshold, efficiency, loss by layer, group index, warnings |
| `eel_sim/gain.py` | Gain curves, threshold current, modulation (Coldren, Tables 4.4 and 4.5, Ch. 5) |
| `eel_sim/materials.py`, `_tables.py`, `fca.py` | Index and doping-absorption database with references, from GAMMA-VCSEL |
| `eel_sim/structure.py` | Layer stack, groups, graded layers |
| `eel_sim/design.py` | The saved file: cross-sections made of lateral regions, and sections along the axis |
| `eel_sim/api.py`, `export.py` | Calls used by the browser, CSV tables |
| `index.html`, `web/` | Interface, adapted from GAMMA-VCSEL |
| `examples/` | Templates: published lasers, with sources and assumptions in their notes |

## Checks

`pip install -e .[test]`, then `pytest`. The browser check is described at the top of `tests/browser/ui_test.js`.

What is verified: slab modes against the exact symmetric slab, leakage against the outward energy flux, loss by layer against the TE closed form,
and Coldren's Table 5.1 and Example 4.7 lasers.

InP template against the published 269 µm laser at 20 °C (Piprek, Abraham and Bowers, 2000):

| Quantity | This tool | Paper |
|---|---|---|
| Mirror loss | 47.3 cm⁻¹ | 47 cm⁻¹ |
| Confinement factor Γ (modal gain / material gain) | 0.078 | 0.074, calculated (0.072 in the 1999 paper) |
| Share of \|E\|² in the wells | 0.071 | not given |
| Differential efficiency, both facets | 0.56 | 0.57, measured |
| Threshold current | 121 mA | 114 mA, measured |
| Threshold current density | 787 A/cm² | 743 A/cm², measured |

The internal loss (10 cm⁻¹) and injection efficiency (0.68) are inputs from the paper's length study of the same lasers, so the
differential efficiency is a consistency check and not a prediction. The gain curve belongs to a similar but different laser (Coldren
Table 4.5), so agreement in threshold is not a validation. With the average of all the paper's lasers (17 cm⁻¹, 0.81) as input, the results differ.

With the gain curve measured by Raring et al. (2004) on similar wells instead, the threshold is 111 mA.

InP templates with ten centered wells and five offset wells, against Raring et al. (2004), 50 µm broad-area lasers:

| Quantity | This tool | Paper |
|---|---|---|
| Confinement, centered wells, paper's indices (share of the field intensity) | 0.123 | 0.123, calculated |
| Confinement, offset wells, paper's indices | 0.014 (0.015 with the text's 175 nm spacer) | 0.016, calculated |
| Confinement, this tool's material indices | 0.143 centered, 0.010 offset | |
| Loss from doping, centered and offset | 4.9 and 0.9 cm⁻¹ | 26 and 23 cm⁻¹ total, measured |
| Threshold current density, offset wells, 1400 µm | 1800 A/cm² | 1240 A/cm², from the paper's gain fit |

The paper's indices are read from its Fig. 2 (±0.003) and are the templates' default. The confinement depends strongly on the index
model, most of all for offset wells. Doping explains only a small part of the measured internal loss. Absorption by carriers in the
wells is a separate option, below.

InP template with seven offset wells, against Sysak et al. (2006, 2007), 50 µm broad-area lasers. The material indices are this tool's and
the gain curve is Raring's, so nothing is fitted to these lasers except their measured loss:

| Threshold modal gain (cm⁻¹) | This tool (A/cm²) | Measured (A/cm²) |
|---|---|---|
| 18 | 394 | 365 |
| 23.7 | 429 | 410 |
| 27.6 | 455 | 450 |
| 35.3 | 511 | 540 |
| 58 | 718 | 850 |

The confinement factor is 0.059 here and 0.062 in the paper. The measured points are read from a plot. The papers do not say whether
their current densities include the injection efficiency; both are read the same way.

GaAs template, 808 nm, one GaAsP well, TM light, against Knauer et al. (2005), 100 µm by 1 mm lasers. The gain curve is fitted to structure D;
the other rows are predictions, with the paper's internal loss and efficiency as input:

| Structure (confinement layer) | Modal gain coefficient, tool / measured (cm⁻¹) | Threshold, tool / measured (mA) |
|---|---|---|
| A (0.75 µm) | 19.7 / 17.7 | 260 / 279 |
| B (1.0 µm) | 16.5 / 16.0 | 303 / 291 |
| C (1.2 µm) | 14.9 / 14.8 | 335 / 314 |
| D (1.5 µm), fitted | 13.2 / 13.2 | 387 / 354 |
| E (2.0 µm) | 11.6 / 11.8 | 446 / 402 |

GaAs template, 1150 nm, thick GaAs waveguide, against Erbert et al. (2005). The gain curve is fitted to the two-well laser:

| Quantity | This tool | Paper |
|---|---|---|
| Confinement factor, two wells | 0.0071 | 0.0074, calculated |
| Confinement factor, one well | 0.0035 | 0.0035, calculated |
| Modal gain coefficient, one well, 0.2 / 2.0 / 3.4 µm waveguide | 21.5 / 8.3 / 5.4 cm⁻¹ | 22 / 9 / 6 cm⁻¹, measured |
| Threshold current density, 1 mm (fitted laser) | 334 A/cm² | 310 A/cm², measured |
| Threshold current density, 4 mm, coated | 152 A/cm² | 200 A/cm², measured |

The gap at 4 mm is not in the waveguide: the paper's own fit to its length study (110 A/cm², 11 cm⁻¹) also gives 154 A/cm². That study used short pulses on
unmounted, uncoated lasers, and the 4 mm lasers were coated, mounted and run continuously.

GaN template, 412 nm, m-plane, three wells, against Farrell et al. (2011), 15 µm ridges. The gain curve, loss and efficiency come from the
same lasers, so only the confinement is an independent test:

| Cavity length (µm) | Threshold, this tool (kA/cm²) | Same, with the paper's confinement | Measured (kA/cm²) |
|---|---|---|---|
| 150 | 8.7 | 10.9 | 10.5 |
| 300 | 4.9 | 6.0 | 5.9 |
| 600 | 3.1 | 3.7 | 3.75 |
| 900 | 2.6 | 3.0 | 2.95 |
| 1200 | 2.3 | 2.6 | 2.65 |
| 1500 | 2.1 | 2.4 | 2.4 |
| 1800 | 2.0 | 2.3 | 2.25 |

The share of the field in the wells is 0.099 here (Γ = 0.109) and the paper's confinement factor is 0.087. This laser works close to the band gap of its wells, where
InGaN index models differ widely: the ones tried give 0.06 to 0.13. The measured points are read from a plot.

GaN templates, 450 nm, against Muzioł et al. (2012), who calculated these numbers. Layer absorption is the paper's, and the InGaN indices
follow its procedure (GaN index shifted by the difference in band gap) from this tool's GaN index:

| Quantity | Diode A, tool / paper | Diode B, tool / paper |
|---|---|---|
| Share of the field intensity in the well | 0.0088 / 0.0095 | 0.0100 / 0.0101 |
| Internal loss | 26.9 / 26.5 cm⁻¹ | 22.0 / 20.5 cm⁻¹ |
| Of which in the gold contact | 6.2 / 7.3 cm⁻¹ | 1.1 / 1.4 cm⁻¹ |

With this tool's own InGaN model the shares are 0.0108 and 0.0118. The paper gives no cavity length or facet reflectance, and its measured
thresholds (about 28 and 17.5 kA/cm²) are two to three times what the library's c-plane gain curve gives (12.7 and 5.9 kA/cm²), so these templates
test the waveguide only.

c-plane GaN gain curve against Ryu et al. (2008), five lengths of a one-well, 445 nm ridge laser. The curve, confinement (0.007), loss
(10.5 cm⁻¹) and injection efficiency (0.89) are all the paper's, so this is a consistency check. The paper gives no layer table, so there is no template.

| Length | Threshold at the contact, curve / measured |
|---|---|
| 650 µm | 1.87 / 1.86 kA/cm² |
| 1050 µm | 1.50 / 1.52 kA/cm² |
| 1450 µm | 1.36 / 1.38 kA/cm² |

The same group's earlier two-well laser (Ryu et al. 2006, 1.8 × 650 µm, 448 nm) had measured thresholds of 43 to 49 mA at 20 °C (3.7 to 4.2 kA/cm²). The curve gives
about 1.5 with two identical wells, taking the 2008 loss, efficiency, reflectances and confinement per well, since the 2006 paper gives none
of these. Its authors calculate that most holes stay in the p-side well, which identical wells leave out.

InP template, 1.31 µm superlattice, against Babichev et al. (2024): threshold 1.38 kA/cm² here and about 1.4 measured, external efficiency 0.35
and 0.37, at 1 mm. The gain curve, loss and efficiency come from the same lasers, so this is a consistency check.

## How far to trust the one-dimensional results

**Mode solver.** All 13 templates were solved again with separate one-dimensional finite elements (absorbing outer layers, two meshes, extrapolated). n_eff agrees
within 3 × 10⁻⁶ and the loss within 0.012 cm⁻¹ or better. Errors come from the inputs, not from the solver.

**Indices.** At 1550 nm this tool gives 3.165 for InP and 3.364 for InGaAsP with a 1.25 µm gap; the JePPIX foundry manual lists 3.17 and 3.36 (its source may share
data with this tool's model). The composition model for thin wells is the uncertain part. The only measured check found is Raring et al. (2004): the modal gain
coefficients of centered and offset wells are 140 and 20 cm⁻¹, a ratio of 7.0. The confinement ratio is 8.9 with the paper's indices and 13.7 with this tool's
(this assumes both sets of wells have the same material gain). Later ridge lasers of nearly the
same two designs gave 94.1 and 9.1 cm⁻¹, a ratio of 10.3. For wells beside the waveguide core, take the confinement as uncertain by up to 40%.

**Raring's offset wells, 1802 against 1246 A/cm².** The confinement (0.0146 against the paper's 0.016) explains about half of the gap: with 0.016 it is
1522 A/cm². The rest is the gain curve, which is the centered wells' (43 A/cm², 1140 cm⁻¹) and not the offset wells' (41 A/cm², 1250 cm⁻¹).

**What an input error does to the threshold current density (%).** Core index: all layers above the cladding's index.

| Template | Core index +0.01 | Well index −0.05 | Loss +5 cm⁻¹ | η_i −0.1 | J_tr +20% | g_0 −20% |
|---|---|---|---|---|---|---|
| InP, 6 wells | −2 | +4 | +6 | +17 | +20 | +19 |
| InP, 10 centered wells | −1 | +2 | +3 | +13 | +20 | +7 |
| InP, 7 offset wells | 0 | +3 | +8 | +15 | +20 | +14 |
| InP, 5 offset wells | +7 | +16 | +35 | +14 | +20 | +61 |
| GaAs 808 nm, 1 well | −1 | +3 | +46 | +13 | +20 | +27 |
| GaAs 1150 nm, 2 wells | 0 | +6 | +57 | +13 | +20 | +32 |
| GaN 412 nm, 3 wells | −4 | +8 | +13 | +18 | +8 | +15 |
| GaN 450 nm, 1 well | −5 | +9 | +44 | +14 | +20 | +105 |

Not predicted at all: internal loss beyond doping (unless carrier absorption in the wells is switched on), injection efficiency, the gain curve, and its change with temperature or wavelength. Changing the temperature
changes only the indices that depend on it, so the threshold's temperature dependence is not modeled.

## Absorption by the carriers in the wells (option, off by default)

α = Γ k N, with N the carrier density in the wells at threshold (Piprek et al. 1999), solved together with the threshold gain. The default k = 82 × 10⁻¹⁸ cm² and the
density fit N_tr = 1.25 × 10¹⁸ cm⁻³, g_0N = 2400 cm⁻¹ (read from their Fig. 8, 20 °C) are from Piprek et al. (2000) and apply only to InP lasers from 1450 to 1650 nm.

Internal loss with no loss entered, only the layers' doping and this option:

| Laser | Doping | Carriers | Total | Measured |
|---|---|---|---|---|
| Piprek 2000, 6 wells, 269 µm (k was fitted to these lasers) | 0 | 10.9 | 10.9 | 10 |
| Sysak 2006, 7 offset wells, 500 µm | 2.4 | 7.7 | 10.1 | 10 |
| Raring 2004, 10 centered wells, 1400 µm | 4.9 | 14.5 | 19.4 | 26 |
| Raring 2004, 5 offset wells, 1400 µm | 0.9 | 2.1 | 3.0 | 23 |

The 23 cm⁻¹ of the last laser is not explained. The same group later measured 20 cm⁻¹ (centered) and 3 cm⁻¹ (offset) on ridge lasers of nearly the same two designs
(Raring et al., "Demonstration of high saturation power/high gain SOAs"), close to the totals here.

k is uncertain: the 1999 paper fitted 150 × 10⁻¹⁸ cm² to the same kind of laser, which would give 17.2 cm⁻¹ for Sysak's. With the default k, the 1.3 µm template would get
23.6 cm⁻¹ against 11.5 measured, so the default is not offered at 1.3 µm. Carriers in the barriers and confinement layers are left out.

## Cross-section (2D): ridge

The solver finds all field components with third-order edge elements on a mesh whose lines follow the ridge's walls, so a tilted wall is
exact and not a staircase. Perfectly matched layers absorb the light that leaks sideways or into the substrate.

| Test | This tool | Reference |
|---|---|---|
| Rib waveguide, TE and TM, etch 300, 500 and 800 nm | n_eff within 1.5 × 10⁻⁴ | Ivanova, Stoffer and Hammer (2013), read from plots |
| Ridge with one tilted wall (polarization converter), first mode | 3.2226 | 3.2225 and 3.2223, same paper |
| 12 µm wide GaN ridge | the one-dimensional mode, leakage included | `slab.py` |
| Symmetric ridge solved whole or as a half | same n_eff | itself |
| Finer mesh (InP and GaN templates, 3 and 2 µm ridges) | n_eff and Γ unchanged to 6 and 4 digits | itself |

Narrow GaN ridges, 440 nm, 1.5 × 600 µm, against Redaelli et al. (2013, 2015). Threshold gain, compared with the authors' commercial 2D
solver without antiguiding. The well thickness is chosen to give the published vertical confinement (0.038), so the test is of the lateral part:

| Ridge | Wells outside the ridge | Threshold gain, tool / published (cm⁻¹) | Modal absorption without pumping, tool / published (cm⁻¹) |
|---|---|---|---|
| Deep (620 nm etch) | lossless | 1660 / 1700 | |
| Shallow (450 nm etch) | lossless | 1985 / 2000 | |
| Deep | absorbing | 1884 / 1900 | 9 / 8 |
| Shallow | absorbing | 5180 / 5200 | 114 / 110 |

The authors' 4000 cm⁻¹ is taken to fill their averaged 44.5 nm active region (17100 cm⁻¹ if only the wells absorb). That reading is inferred: with 4000 cm⁻¹
in the wells alone the absorption is 2 and 31 cm⁻¹.

**Current spreading and antiguiding** (options, off in a new design) follow model D of the same work: wells within w_s of the ridge get half the gain, carriers
lower the wells' index by (λ/4π) R (g + α₀), and the mode is solved again as the gain rises. w_s, R and α₀ are inputs. With the authors' values (R = 10,
α₀ = 4000 cm⁻¹, w_s = 0.75 µm deep and 1.5 µm shallow) and 17100 cm⁻¹ in the unpumped wells:

| Case | This tool | Published |
|---|---|---|
| Shallow, no spreading, α₀ = 0, R = 4: threshold gain | 2284 cm⁻¹ | about 2250, read from a plot |
| Same, R = 10: highest modal gain, no threshold | 35 cm⁻¹ | about 40, read from a plot |
| Deep, no spreading, absorbing wells, R = 10: threshold gain | 2575 cm⁻¹ | 2400 |
| Deep, all effects: threshold gain | 2114 cm⁻¹ | 2000 |
| Deep, all effects: threshold current | 101 mA | 96 calculated, 90 to 110 measured |
| Shallow, all effects: threshold gain | 2640 cm⁻¹ | 5200 (outer absorption 12000 cm⁻¹) |
| Shallow, all effects: threshold current | 166 mA | 332 calculated, 220 to 330 measured |

Without the two options the currents are 51 and 60 mA. At 20 µm width, where the edges matter little, the density is 5.6 kA/cm² here and about 7 measured (read from a plot).
The shallow ridge disagrees with the published calculation as well as with the measurement. A separate
scalar effective-index calculation with the published equations and inputs gives the same modal loss before pumping as this tool (3.3 against 3.8 cm⁻¹; about 11 to 18
published), so the difference seems to lie in inputs that the publications do not state. Treat shallow narrow ridges with strong antiguiding as uncertain.

Limits: the spreading width is entered, not calculated. Heat and extra scattering at the walls are left out. Unpumped wells are lossless unless an absorption is
entered. Facet reflectances left blank are plane-wave values.

## Cross-section (2D): buried heterostructure

Same solver. A mesa that holds the wells is surrounded by regrown InP, GaAs or GaN; the layers above the mesa's top are uniform and the surface is flat.

| Test | This tool | Reference |
|---|---|---|
| 1.0 × 0.6 µm core, index 3.5, in SiO2, 1550 nm: four modes | 3.26054, 3.20563, 2.99035, 2.98829 | 3.26058, 3.20562, 2.99034, 2.98833 (COMSOL, arXiv:2604.12014, Table 2) |
| 12 µm wide InP mesa | the one-dimensional mode | `slab.py` |
| Mesa solved whole or as a half | same n_eff | itself |

The tool's values are for a mesh twice as fine as the default; the default mesh is within 8 × 10⁻⁴. The same article's other case (Si3N4 in SiO2, Table 1) does not agree with its
stated core index of 1.9964: the tool gives 1.8123 for the first mode, not 1.7931. With 1.979 the tool gives 1.796, so the listed values seem to be for a lower index.

Tsang et al. (1991), 1.3 µm, eight wells, semi-insulating InP. The paper does not give the width of the active region; 1.5 µm is assumed. The gain curve is fitted to
the four uncoated lasers of Fig. 1, so only the coated ones are a test:

| Facets, length | This tool | Measured |
|---|---|---|
| One at 85%, 250 µm | 6.2 mA | 6.2 mA (Fig. 3; 5 to 8 mA in the text) |
| About 50% and 85%, 250 µm | 4.9 mA | 3.9 mA |
| 5% and 85%, 750 µm | 15.8 mA | below 13 mA |

Limits: all current passes through the wells in the mesa. Leakage around it, recombination at its walls, scattering there and heat are not calculated.

## Far field

Plane-wave expansion of the mode at the facet, matched to air (`farfield.py`; obliquity factor of Hockham 1973). Vertical full widths at half maximum, nothing fitted:

| Laser | This tool | Paper |
|---|---|---|
| Knauer 2005, 808 nm, structures A to E | 30.6, 24.9, 21.6, 18.1, 14.4° | 34, 26, 21, 18, 15°, measured |
| Erbert 2005, 1150 nm, two wells, 3.4 µm waveguide (95% of the power) | 19.7° (32.1°) | 20° (35°), measured |
| Same, one well, 2.0 and 3.4 µm waveguides | 30.3 and 19.5° | 29 and 19°, measured |
| Same, one well, 0.2 µm waveguide, thick claddings | 34.4° | 32° measured, about 34° calculated |

The last laser's cladding thickness is not given. With 900 nm its mode leaks into the substrate and the width is 42.8°.

Lateral widths of Redaelli's 1.5 µm GaN ridges, with current spreading and antiguiding on:

| Ridge | This tool | Calculated by the authors | Measured |
|---|---|---|---|
| Deep (620 nm etch) | 14.4° | 14.6° | 12.6° |
| Shallow (450 nm etch) | 11.9° (8.7° with both off) | 6.3° | 6.2° |

The shallow ridge does not agree, as with its threshold. For a 12 µm wide mesa the vertical far field of the 2D mode equals that of the stack alone within 0.3°.

## Heat and p-side down mounting

Steady heat equation in the cross-section, bilinear finite elements that follow the side walls (`heat.py`). Off by default. Thermal resistances, nothing fitted:

| Laser | This tool | Paper |
|---|---|---|
| Nakwaski 1990, 1.3 µm InP ridge, p-side down, 5 × 200 µm | 52.6 K/W | 55 to 61 measured; 52 or 59 calculated |
| Same, no solder beside the ridge | 101 K/W | 80 to 82 measured on silicon; 83 or 114 calculated |
| Martin 1992, 670 nm ridge on GaAs, slope of R against 1/κ of the submount, p-side up and down | 44.5 and 56.6 cm⁻¹ | 44 and 59 cm⁻¹, calculated |
| Same, p-side up: change of R with 0.2 and 0.9 µm of gold on top | −17 and −28% | −17 and −29%, calculated |
| Dąbrówka 2022, GaN ridge, p-side up on copper, L = 600, 900, 1200 µm, their conductivities | 34.1, 22.7, 17.1 K/W | 34.3, 22.3, 16.9 K/W, calculated |

The etch depth of the Martin laser is not published; 1 µm is assumed. All heat is released in the pumped wells and nothing varies along the cavity.
Conductivities are values near 300 K; those without a source are marked as assumed in the Heat tab. The output power with heating uses entered T0, T1,
diode voltage and series resistance and has not been compared with a measured laser.

## DFB gratings

Coupled-wave equations with a phase shift and reflecting facets (`grating.py`); κ from the effective index along one period. Off by default. Mirror loss times length, α_m L, unless noted:

| Case | This tool | Compared with |
|---|---|---|
| No grating, facets only | ln(1/r₁r₂) | the same, exact |
| 200 µm lasers, κL = 1.25 to 1.55, air facets, four choices of facet phase, shift and duty cycle | within 1%, wavelength within 0.01 nm | exact transfer matrix through every index step |
| Quarter-wave shift, κL = 1: laser and next mode | 3.05 and 4.34 | 3.1 and 4.4, Coldren Example 3.6 |
| Same, side-mode suppression at 4 I_th from the book's gains | 48.8 dB | 48.8 dB, Coldren Example 3.7 |
| One facet of 90%, κL = 1, best phase: laser and next mode | 1.07 and 1.81 | 1.2 (text; about 1.05 in Fig. 3.28) and 1.8, Coldren |
| κ of 50 nm triangular grooves in a 0.3 µm guide, 1.55 µm | 110 cm⁻¹ | 107 cm⁻¹, Coldren Example 8.1 |
| κ of a buried second-order grating, 980 nm, for seven distances to the wells (0.35 to 0.95 µm) | same decay within 2%, size +33% | Wenzel 2004, Fig. 2, calculated |

Wenzel's layer thicknesses and indices are not all published; an index of 3.42 instead of 3.45 for the grating layer brings the size within 12%. No measured DFB laser with a
complete layer table has been compared yet. Hole burning, radiation from higher-order gratings and the change of gain with wavelength are left out.

## DBR lasers

Gain section between complex reflectivities (`dbr.py`). Off by default.

| Case | This tool | Compared with |
|---|---|---|
| Three modes of a laser with front grating, phase section and lossy rear grating | gain within 2%, wavelength within 0.03 nm | exact transfer matrix through every index step |
| Output plus internal loss | equals the light made, to 1e-6 | conservation |
| Three-section laser, efficiency of the two ends | within 3% of 0.236 and 0.307 | Coldren Example 3.5 |
| Same, mode spacing | 0.71 nm | 0.702 nm, Coldren Example 3.5 |
| Two-section laser, mode spacing and threshold modal gain | within 1% | Coldren Example 8.1 |
| Oh 2019, 1.31 µm buried tunable laser, slope at the cleaved facet | 0.25 W/A (0.22 to 0.31) | 0.24 W/A, measured |

For the Oh laser the injection efficiency, the losses and one spacer are assumed, so the agreement shows consistency, not a prediction. Its threshold (10 mA) needs a gain curve that is not published.
The grating's peak moves by λΔn/n_g, where Coldren's example divides by n. Reflections at the joints, the current or heat behind an index change, and the change of gain with wavelength (unless the design has a gain spectrum) are left out.

## SGDBR lasers (sampled gratings)

Each burst and each gap between bursts is solved exactly (`dbr.py`), without an averaged coupling.

| Case | This tool | Compared with |
|---|---|---|
| Three modes of a laser with two sampled mirrors and a phase section | gain within 2%, wavelength within 0.03 nm | exact transfer matrix through every index step |
| Mirror with ten 5 µm bursts every 50 µm: reflectance without and with loss, peak spacing | 0.819, 0.721, 6.33 nm | 0.819, 0.714, 6.32 nm, Coldren Example 8.2 |
| Same, width of a peak | 0.92 nm | 2.76 nm in the same example, which puts the penetration depth into the formula for a grating's full length |
| Four-section laser: threshold modal gain × length, efficiency, mode spacing, threshold | within 1%, 0.36, 0.41 nm, 33.4 mA | Coldren Example 8.3: 0.37, 0.4 nm, 33.6 mA |
| Verrinder 2021, 1033 nm GaAs: heights of eight reflection peaks | within 0.05 | their calculated Fig. 1(c) |
| Same, laser wavelengths as the front mirror is tuned | 1032.8, 1037.6, 1042.6, 1047.6, 1052.7 nm | 1032.6, 1037.6, 1042.6, 1047.6, 1052.6 nm, measured |
| UCSB InP laser: threshold, gain curve from 3 µm wide amplifiers | 37 mA | 35 to 39 mA, measured on similar lasers |
| Same, gain curve from 50 µm wide lasers | 10 mA | same |
| Same, widest tuning range | 45 nm | 28 to more than 40 nm, measured on similar lasers |

For the Verrinder laser the group index (3.65) comes from the paper's own calculated spectrum and the passive loss (2 cm⁻¹) is chosen to match its peaks, so the measured wavelengths test the Vernier tuning, not the index model.
A 3 µm ridge of this InP platform needs about 3.5 times the current density of a 50 µm wide laser for the same gain. Changing the mirrors, losses and injection efficiency within reason gives 18 mA at most, so the gap lies in the narrow gain section.
Spreading current and diffusing carriers are likely reasons, but the papers do not separate them. A curve from wide lasers can therefore predict a narrow ridge badly.

## Modulators

Reverse-biased section behind the laser (`eam.py`). Off by default. Nothing is fitted to the measurements below.

| Case | This tool | Compared with |
|---|---|---|
| Kramers-Kronig integral | within 1e-5 | an oscillator with a known index and absorption |
| UCSB 2006, 400 µm, extinction at -2 / -3 / -4.5 V, 1533 nm | 10.8 / 18.4 / 31.2 dB | 9.5 / 17.5 / 33.5 dB, measured (read from Sysak 2006, Fig. 3) |
| Same, 1545 nm | 8.9 / 15.4 / 26.6 dB | 8 / 14 / 25 dB |
| Same, 1560 nm | 7.0 / 12.3 / 21.8 dB | 6 / 11 / 21 dB |
| Same, chirp at 1560 nm and -0.5 / -1 / -1.5 / -2.5 / -4 V | 1.7 / 1.3 / 1.1 / 0.8 / 0.6 | 2.0 / 1.4 / 0.8 / 0.65 / 0.5, measured with a large signal |
| Same, bandwidth, 3 µm junction, 50 Ω, 0.05 pF pad (assumed) | 3.9 GHz at -3 V | 4 GHz, measured |
| 0.3 µm undoped guide, gap 1.45 µm, light 1.55 µm, 0 to 2 V | 176 cm⁻¹ | 140 cm⁻¹, Coldren Example 8.6 |
| Morrison 2007, 350 nm guide, gap 1.395 µm, no voltage, 1420 / 1450 nm | 414 / 37 cm⁻¹ | 362 / 42 cm⁻¹, measured |
| Same at -6 V, 1450 / 1500 / 1545 nm | 1472 / 577 / 241 cm⁻¹ | 599 / 160 / about 60 cm⁻¹, measured |

The last row is a clear miss: the calculation is 2.5 to 4 times too high if the whole voltage falls across the 350 nm. Spreading it over 550 nm brings 1500 and 1545 nm close, but the paper does not say whether that is so.
Band gap and tail width matter most, so a measured table is better than the calculation where one exists. Excitons, band filling, heating, saturation and reflections back into the laser are left out.

## Photonic circuits

Scattering matrices of all parts, solved together at every wavelength (`pic.py`), with waveguide parts from the 2D solver (`lateral.py`).

| Case | This tool | Compared with |
|---|---|---|
| Bent slab, radius 100 and 200 µm | index within 1e-5, loss within 1% | numerical integration of the exact equation |
| Circuit without loss, with ring paths, grating and mirror | power conserved to 1e-9 | conservation |
| Ring with one coupler, highest and lowest transmission | within 0.1% (highest) | closed formula, Coldren Example 6.6 |
| Rabus 2002, 1.8 µm rib, 6 µm wide 2×2 splitter, length for equal outputs | 160 µm | 148.6 µm and 150 to 175 µm, two calculations there; 150 µm used in the devices |
| Same work, four rings, spacing of the resonances | 47.9 / 91.6 / 89.7 / 54.6 GHz | 49 / 94 / 91.4 / 56 GHz, measured |
| Same, width of a resonance | 0.040 / 0.126 / 0.127 / 0.076 nm | 0.04 / 0.137 / 0.12 / 0.08 nm, measured |
| Same, depth of a resonance | 19.9 / 12.7 / 14.7 / 13.7 dB | above 20 / 13 / 14 / 14 dB, measured |
| Same, coupler, length for complete crossing, gap 0.8 / 0.9 / 1.0 µm, gap etched as deep as the sides | 1.32 / 1.66 / 2.08 mm | 0.50 / 0.77 / 1.00 mm, fitted there to measurements |
| Same, gap etched 90 nm less deeply (assumed) | 0.77 / 0.94 / 1.15 mm | same |

For the rings the power coupling and the round-trip loss are the published ones, so they test the circuit solution and the group index. The coupler is a miss with an even etch depth; the dissertation says that its gaps are etched less deeply but not by how much, so the coupling cannot be tested.
The common effective index method gives 0.31 / 0.39 / 0.48 mm for these couplers, about four times shorter than the 2D solver, so it is not used.
Not compared with a measurement: bend loss. Left out: reflections at joints, amplifier saturation and noise, signals in time.

## References

D. G. Rabus, dissertation, TU Berlin (2002), free on depositonce.tu-berlin.de. M. Heiblum, J. H. Harris, IEEE J. Quantum Electron. 11, 75 (1975).
L. B. Soldano, E. C. M. Pennings, J. Lightwave Technol. 13, 615 (1995).

W. Franz, Z. Naturforsch. 13a, 484 (1958). L. V. Keldysh, Sov. Phys. JETP 7, 788 (1958). B. R. Bennett, R. A. Soref, IEEE J. Quantum Electron. 23, 2159 (1987).
B. R. Bennett, R. A. Soref, J. A. del Alamo, IEEE J. Quantum Electron. 26, 113 (1990). S. Adachi, J. Appl. Phys. 53, 8775 (1982).
I. Vurgaftman, J. R. Meyer, L. R. Ram-Mohan, J. Appl. Phys. 89, 5815 (2001). G. B. Morrison et al., Solid-State Electron. 51, 16 (2007).


S. H. Oh et al., Opt. Express 27, 29241 (2019). P. Verrinder et al., 27th Int. Semiconductor Laser Conf., WA2.2 (2021), DOI 10.1109/ISLC51662.2021.9615662.
J. S. Barton et al., IEEE J. Sel. Topics Quantum Electron. 9, 1113 (2003). M. N. Sysak et al., IEEE Photon. Technol. Lett. 18, 1630 (2006). J. Piprek et al., Proc. SPIE 5349 (2004).


H. Kogelnik, C. V. Shank, J. Appl. Phys. 43, 2327 (1972). H. Wenzel et al., Proc. SPIE 5594, 110 (2004).


W. Nakwaski, W. Both, Opt. Appl. 20, 125 and 143 (1990). O. J. F. Martin, G.-L. Bona, P. Wolf, IEEE J. Quantum Electron. 28, 2582 (1992).
D. Dąbrówka et al., Opto-Electron. Rev. 30, e144115 (2022). M. Kuc, R. P. Sarzała, Opt. Appl. 39, 663 (2009).
S. Adachi, J. Appl. Phys. 54, 1844 (1983). G. R. Jaffe et al., ACS Appl. Mater. Interfaces 11, 11970 (2019).

G. A. Hockham, Electron. Lett. 9, 389 (1973).

JePPIX design manual, Part 5, Appendix B, Table B.1 (2025).

W. T. Tsang et al., Appl. Phys. Lett. 59, 3084 (1991). E. Simsek, arXiv:2604.12014 (2026).

Coldren: L. A. Coldren, S. W. Corzine, M. L. Mašanović, *Diode Lasers and Photonic Integrated Circuits*, 2nd ed., Wiley (2012).

J. Piprek, P. Abraham, J. E. Bowers, IEEE J. Sel. Topics Quantum Electron. 5, 643 (1999), and IEEE J. Quantum Electron. 36, 366 (2000).

J. W. Raring, E. J. Skogen, S. P. DenBaars, L. A. Coldren, J. Crystal Growth 273, 26 (2004).

M. N. Sysak et al., IEEE Photon. Technol. Lett. 18, 1630 (2006); wavelength-converter manuscript in the 2007 reprint book of L. A. Coldren's group.

A. Knauer et al., Semicond. Sci. Technol. 20, 621 (2005).

G. Erbert et al., IEEE J. Sel. Topics Quantum Electron. 11, 1217 (2005); F. Bugge et al., IEEE Photon. Technol. Lett. 17, 1145 (2005).

R. M. Farrell et al., Appl. Phys. Lett. 99, 171115 (2011).

H. Y. Ryu et al., Appl. Phys. Lett. 93, 011105 (2008); Appl. Phys. Lett. 89, 031122 (2006).

G. Muzioł et al., Acta Phys. Pol. A 122, 1031 (2012).

A. Babichev et al., arXiv:2408.02469 (2024).

L. Redaelli et al., IEEE J. Quantum Electron. (2015), arXiv:1603.02528; L. Redaelli, dissertation, TU Berlin (2013).

O. V. Ivanova, R. Stoffer, M. Hammer, arXiv:1307.1315 (2013): rib waveguide and polarization converter.

J.-F. Lee, D.-K. Sun, Z. J. Cendes, IEEE Trans. Microwave Theory Tech. 39, 1262 (1991); J. Jin, *The Finite Element Method in Electromagnetics*, 3rd ed., Wiley (2014).

W. C. Chew, W. H. Weedon, Microwave Opt. Technol. Lett. 7, 599 (1994): absorbing layers as complex coordinates.
