# Wave-Induced Pressure Momentum under Background Currents

[![Paper DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.dynatmoce.2026.101695-blue)](https://doi.org/10.1016/j.dynatmoce.2026.101695)
[![Journal](https://img.shields.io/badge/Journal-Dynamics%20of%20Atmospheres%20and%20Oceans-0072B2)](https://doi.org/10.1016/j.dynatmoce.2026.101695)
[![Language](https://img.shields.io/badge/Language-Fortran%2090-734f96)](#repository-structure--code-map)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](./LICENSE)

This repository provides supplementary Fortran parameterization subroutines, wave–circulation coupling modules, and diagnostic configurations accompanying our paper:

> **Lu, J., Han, G., Sheng, J., Teng, Y., Ji, C., & Qiao, F. (2026).** Wave-induced pressure momentum under background currents and its impact on coastal dynamics. *Dynamics of Atmospheres and Oceans*, **115**, 101695. https://doi.org/10.1016/j.dynatmoce.2026.101695

---

## Why Use This Parameterization?

Standard non-breaking wave-induced mixing ($B_v$) and vortex-force / radiation-stress frameworks generally assume weak or horizontally/vertically uniform ambient flows. However, in strong current regimes (e.g., western boundary currents, tidal jets) and coastal shallow waters, **strong ambient velocity shear actively modulates wave-induced pressure momentum** and alters vertical momentum fluxes as well as tracer mixing profiles.

This parameterization explicitly couples surface wave parameters (significant wave height $H_s$, peak wave period $T_p$, wavenumber $k$, and finite-depth hyperbolic attenuation) with ambient vertical current shear ($\partial \mathbf{U}/\partial z$), enabling ocean general circulation models (OGCMs) and coastal models to:

1. Capture shear-modulated wave-induced pressure momentum fluxes (`VUFb_wv`, `VVFb_wv`) in the upper ocean and coastal water column.
2. Diagnose and incorporate background-current-modulated vertical diffusivity (`km_wv_cd`) into K-Profile Parameterization (KPP) or two-equation turbulence closures.
3. Evaluate wave–current coupling impacts alongside or independently of classical wave-induced mixing ($B_v$).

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

## Porting to Regional & Coastal Ocean Models (ROMS / CROCO / FVCOM / MOM6)

To integrate this parameterization into your own regional or coastal ocean circulation model:

1. **Compute the dimensionless wave profile (`km_wv`):** Copy or adapt `intact_mixture_km_wv` from [`mwmcor_mod.F90`](./mwmcor_mod.F90), feeding your wave module's (e.g., SWAN, WW3, WAM, or offline wave forcing) significant wave height $H_s$, peak period $T_p$, local water depth $h$, and layer depths $z$.
2. **Couple with ambient vertical shear:** Follow the vertical shear coupling block in [`vertical_mix.F90`](./vertical_mix.F90) (search for `!---------- end luj momentum flux -----`) to multiply the dimensionless wave profile by local vertical shear magnitude $|\partial \mathbf{U}/\partial z|$ (note unit conversions: POP2 uses CGS `cm` / `cm² s⁻¹`, whereas ROMS/FVCOM/MOM6 typically use MKS `m` / `m² s⁻¹`).
3. **Update vertical viscosity / diffusivity:** Add the resulting shear-modulated diffusivity to your vertical mixing scheme (e.g., KPP, Mellor–Yamada 2.5, or $k$–$\varepsilon$, as demonstrated in [`vmix_kpp.F90`](./vmix_kpp.F90)).

---

## Citation

If you use these routines or build upon the theoretical framework in your ocean or coastal model (e.g., CESM/POP2, FIO-ESM, ROMS, CROCO, FVCOM, MOM6), please cite:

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
- **License:** Distributed under the [MIT License](./LICENSE).
