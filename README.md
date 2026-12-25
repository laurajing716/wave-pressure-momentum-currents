# Wave-Induced Pressure Momentum under Background Currents

[![Paper DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.dynatmoce.2026.101695-blue)](https://doi.org/10.1016/j.dynatmoce.2026.101695)
[![Journal](https://img.shields.io/badge/Journal-Dynamics%20of%20Atmospheres%20and%20Oceans-0072B2)](https://doi.org/10.1016/j.dynatmoce.2026.101695)
[![Model](https://img.shields.io/badge/Model-CESM%20%2F%20POP2--MASNUM-E66100)](#cesm--pop2-integration--quick-start)
[![Language](https://img.shields.io/badge/Language-Fortran%2090-734f96)](#repository-structure--code-map)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](./LICENSE)

This repository provides the **CESM / POP2–MASNUM** Fortran parameterization subroutines, wave–circulation coupling modules, and case configuration templates accompanying our paper:

> **Lu, J., Han, G., Sheng, J., Teng, Y., Ji, C., & Qiao, F. (2026).** Wave-induced pressure momentum under background currents and its impact on coastal dynamics. *Dynamics of Atmospheres and Oceans*, **115**, 101695. https://doi.org/10.1016/j.dynatmoce.2026.101695

---

## Why Use This Parameterization?

Standard non-breaking wave-induced mixing ($B_v$) and vortex-force / radiation-stress frameworks generally assume weak or horizontally/vertically uniform ambient flows. However, in strong current regimes (e.g., western boundary currents, tidal jets) and coastal shallow waters, **strong ambient velocity shear actively modulates wave-induced pressure momentum** and alters vertical momentum fluxes as well as tracer mixing profiles.

This parameterization extends the subsurface wave form-drag framework (Mellor, 2003, 2013) by introducing the **wave–current interaction pressure stress** ($\tau_{\mathrm{Prs\_cw}}$) arising from phase-dependent dynamic pressure variations under vertical shear of the background flow:

$$\tau_{\mathrm{Tot}} = \tau_{\mathrm{Tur\_cur}} + \tau_{\mathrm{Tur\_wv}} + \tau_{\mathrm{Prs\_wnd}} + \tau_{\mathrm{Prs\_cw}}$$

$$\tau_{\mathrm{Prs\_cw}} = C_{d\_\mathrm{prs}} \sqrt{\left(\frac{\partial U}{\partial z} z_r\right)^2 + \left(\frac{\partial V}{\partial z} z_r\right)^2} \left(\frac{\partial U}{\partial z} z_r,\ \frac{\partial V}{\partial z} z_r\right) = K_{M\_\mathrm{cw}} \left(\frac{\partial U}{\partial z},\ \frac{\partial V}{\partial z}\right)$$

where the subsurface wave drag coefficient $C_{d\_\mathrm{prs}}$ (`km_wv` / `TLJ_w` in the code) and wave-induced equivalent roughness $k_s$ at depth $z$ are parameterized as:

$$C_{d\_\mathrm{prs}} = \left[\frac{\kappa}{\ln(30 z_r / k_s)}\right]^2, \qquad k_s = C_1 \frac{(2 a_z)^2}{\lambda}, \qquad a_z = \frac{H_s}{2} \frac{\sinh k(h + z)}{\sinh(kh)}$$

with von Kármán constant $\kappa = 0.4$, reference layer thickness $z_r = 1\ \mathrm{m}$, significant wave height $H_s$, wavelength $\lambda$, wavenumber $k$, water depth $h$, and empirical roughness coefficient $C_1 = 8.0$ (Smith et al., 2011; configurable up to $27.7$ following Grant & Madsen, 1982).

### Key Findings from Coupled POP2–MASNUM Experiments (`gx1v6`, 61 Vertical Layers)
1. **Magnitude & Vertical Penetration:** Kinematic wave-induced pressure stress reaches up to **$0.86\ \mathrm{m^2\ s^{-2}}$** in the upper ocean (peaking near $15\ \mathrm{m}$) and penetrates deeper ($100\text{–}300\ \mathrm{m}$) in boundary current systems than classical non-breaking wave mixing ($B_v$) alone.
2. **Reduction of Subsurface Temperature Biases:** Evaluated against PHC3.0 climatology across 11 global sections, subsurface ($20\text{–}60\ \mathrm{m}$) summer temperature mean absolute errors (MAEs) are reduced by up to **$0.99^\circ\mathrm{C}$** in the Tsushima Warm Current (with $K_{M\_\mathrm{cw}}$ contributing ~75–80% of the improvement) and **$0.17^\circ\mathrm{C}\text{–}0.26^\circ\mathrm{C}$** across major western and eastern boundary currents (Kuroshio, Agulhas, East Australian, and Brazil Currents).
3. **Complementarity with $B_v$:** While $B_v$ excels in open-ocean upper-layer mixing, $K_{M\_\mathrm{cw}}$ dominates in strong-shear boundary current and coastal regimes; combining $B_v + K_{M\_\mathrm{cw}}$ yields optimal global skill.

---

## Coupling Workflow & Architecture

```mermaid
flowchart LR
    A["MASNUM Wave Core<br/>(mwmcor_mod.F90)<br/>intact_mixture_km_wv"] -->|"km_wv"| B["Wave Coupling Interface<br/>(mwmsub_mod.F90)<br/>mwmsub_getvar"]
    B -->|"TLJ_w"| C["POP2 Wave Driver<br/>(mwave.F90)<br/>mwave_driver & tavg"]
    C -->|"TLJ_w × |∂U/∂z|"| D["Vertical Momentum Flux<br/>(vertical_mix.F90)<br/>VUFb_wv, VVFb_wv, km_wv_cd"]
    D -->|"km_wv_cd"| E["KPP Tracer Mixing & Output<br/>(vmix_kpp.F90)<br/>VDC (Temp/Salt) & tavg"]
```

---

## Repository Structure & Code Map

The reference implementation is provided for the coupled **CESM 1.2.2 / FIO-ESM 2.0 (POP2 + MASNUM Surface Wave Model)** framework and is structured so the core physics subroutine (`intact_mixture_km_wv`) can be cleanly ported to regional and coastal ocean models (**ROMS, CROCO, FVCOM, MOM6, SCHISM, MITgcm**).

### 1. Core Fortran Parameterization & Coupling Modules

| File | Key Subroutines / Variables | Role |
| :--- | :--- | :--- |
| [`mwmcor_mod.F90`](./mwmcor_mod.F90) | `intact_mixture_km_wv` | **Core wave parameterization subroutine.** Computes the vertical profile of the dimensionless wave-induced pressure-momentum coefficient (`km_wv`) from $H_s$ (`h1_3`), peak period (`tpf`), wavenumber (`wvk`), wave steepness (`wv_stp`), and finite-depth vertical attenuation $\sinh[k(z+h)]/\sinh(kh)$. |
| [`mwmsub_mod.F90`](./mwmsub_mod.F90) | `mwmsub_forward`, `mwmsub_getvar` | Wave-to-circulation coupling wrapper exposing 3D `km_wv` alongside classical `bv` (`intact_mixture_bv`). |
| [`mwave.F90`](./mwave.F90) | `TLJ_w`, `TBV_w`, `HS_w`, `US_w`, `VS_w` | POP2 wave driver module allocating, updating, and registering time-averaged diagnostic output (`tavg_TLJ`). |
| [`vertical_mix.F90`](./vertical_mix.F90) | `VUFb_wv`, `VVFb_wv`, `km_wv_cd` | Couples `TLJ_w` with resolved vertical velocity shear (`u_623`, `v_623`) to update vertical momentum fluxes and compute effective diffusivity `km_wv_cd`. |
| [`vmix_kpp.F90`](./vmix_kpp.F90) | `VDC`, `km_wv_cd0`, `tavg_km_wv_cd` | Adds `km_wv_cd` to KPP vertical tracer diffusivity (`VDC` for temperature and salinity) and archives 3D `km_wv_cd` diagnostics. |
| [`baroclinic.F90`](./baroclinic.F90) | `baroclinic_driver` | POP2 baroclinic momentum integration driver compatible with the modified vertical mixing routines. |

### 2. Case Configuration & Diagnostic Templates

| File / Directory | Description |
| :--- | :--- |
| `env_case.xml`, `env_build.xml`, `env_mach_pes.xml` | Coupled case configuration (`2000_DATM%NYF_SLND_CICE_POP2_DROF%NYF_SGLC_SWAV`). |
| `env_run.xml*` | Run configurations including 2-year, 5-year (cold start), and 25-year (hot start) integration templates. |
| `user_nl_pop2`, `user_nl_cice`, `ocn_modelio.nml` | Component namelist customizations. |
| `gx1v6_tavg_contents*`, [`run/`](./run) | POP2 `tavg` diagnostic stream definitions (with and without `km_wv_cd`), vertical grid (`gx1v6_vert_grid`), and resolved `pop2_in` / `ice_in` namelists. |

---

## CESM / POP2 Integration & Quick Start

### 1. Applying in CESM / FIO-ESM (`POP2` + `MASNUM` Wave Component)

1. Create a coupled ocean–wave CESM case (e.g., compset `2000_DATM%NYF_SLND_CICE_POP2_DROF%NYF_SGLC_SWAV`, grid `gx1v6` or regional/high-resolution CESM grid; see [`env_case.xml`](./env_case.xml) and [`env_run.xml`](./env_run.xml)).
2. Place the modified Fortran source modules ([`mwmcor_mod.F90`](./mwmcor_mod.F90), [`mwmsub_mod.F90`](./mwmsub_mod.F90), [`mwave.F90`](./mwave.F90), [`vertical_mix.F90`](./vertical_mix.F90), [`vmix_kpp.F90`](./vmix_kpp.F90), and [`baroclinic.F90`](./baroclinic.F90)) into your case's `$CASEROOT/SourceMods/src.pop2/` directory.
3. Copy [`gx1v6_tavg_contents`](./gx1v6_tavg_contents) (which enables 3D `km_wv_cd` and `TLJ_w` diagnostic outputs) and namelist settings ([`user_nl_pop2`](./user_nl_pop2), [`user_nl_cice`](./user_nl_cice)), then build and submit the case.

### 2. Adapting to Other Ocean Components (MOM6 / ROMS / CROCO / FVCOM)

Because CESM3 transitions its ocean component toward MOM6 and coastal researchers also use regional models:
1. **Dimensionless wave profile (`km_wv`):** Adapt `intact_mixture_km_wv` from [`mwmcor_mod.F90`](./mwmcor_mod.F90) using significant wave height $H_s$, peak period $T_p$, local depth $h$, and layer depth $z$ (from WW3/MASNUM/SWAN or wave forcing).
2. **Ambient vertical shear coupling:** Multiply `TLJ_w` by resolved vertical shear $|\partial \mathbf{U}/\partial z|$ as implemented in [`vertical_mix.F90`](./vertical_mix.F90) (note unit conversion: POP2 uses CGS `cm` / `cm² s⁻¹`, whereas MOM6/ROMS/FVCOM use MKS `m` / `m² s⁻¹`), and add the resulting diffusivity to KPP or two-equation vertical mixing ([`vmix_kpp.F90`](./vmix_kpp.F90)).

---

## Citation

If you use these routines or build upon the theoretical framework in **CESM / POP2, FIO-ESM**, or other global/coastal ocean models, please cite:

```bibtex
@article{Lu2026DAO,
  title     = {Wave-induced pressure momentum under background currents and its impact on coastal dynamics},
  author    = {Lu, Jing and Han, Guoqi and Sheng, Jinyu and Teng, Yong and Ji, Chao and Qiao, Fangli},
  journal   = {Dynamics of Atmospheres and Oceans},
  volume    = {115},
  pages     = {101695},
  year      = {2026},
  publisher = {Elsevier},
  doi       = {10.1016/j.dynatmoce.2026.101695},
  url       = {https://doi.org/10.1016/j.dynatmoce.2026.101695}
}
```

*(You can also click **"Cite this repository"** in the top-right sidebar on GitHub to export APA or BibTeX citations directly.)*

---

## Contact & License

- **Corresponding / Lead Code Contact:** Jing Lu (`laurajing716@gmail.com`)
- **Author Academic Homepage & Accepted Manuscript (AAM):** [https://laurajing716.github.io](https://laurajing716.github.io)
- **ResearchGate Profile:** [https://www.researchgate.net/profile/Jing-Lu-27](https://www.researchgate.net/profile/Jing-Lu-27)
- **License:** Distributed under the [MIT License](./LICENSE).
