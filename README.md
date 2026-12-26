# Peng-Robinson density for methane and carbon dioxide

This MATLAB project calculates pure CH₄ and CO₂ densities with the Peng-Robinson (PR) equation of state and the ideal gas law. Run `ExampleFluidDensities` to plot both models at 35 °C over 0.1 to 30 MPa.

## Change to the default phase

**The three-argument PR call now selects the stable fluid branch.** Earlier versions always used the largest real compressibility factor, which can describe metastable vapour. Recalculate subcritical results that depend on that choice. The PR coefficients, fluid constants, ideal gas helper and demo script are unchanged.

| Fluid | Temperature | Absolute pressure | Previous density | Stable PR density |
|---|---:|---:|---:|---:|
| CO₂ | 0 °C | 3 MPa | 78.023 kg/m³ | 78.023 kg/m³ |
| CO₂ | 0 °C | 4 MPa | 126.388 kg/m³ | 919.677 kg/m³ |
| CH₄ | −100 °C | 3 MPa | 63.903 kg/m³ | 309.007 kg/m³ |

## Use

Pass absolute pressure in **Pa** and temperature in **°C** as finite real numeric scalars. Pressure must be positive and temperature above −273.15 °C. The output is mass density in **kg/m³**. Use lower-case character vectors or scalar strings for the fluid and phase.

```matlab
[rho, s] = computeDensityPengRobinson(4e6, 0, 'co2');
% rho = 919.677 kg/m^3, s.phase = 'liquid', s.status = 'stable'

[rv, v] = computeDensityPengRobinson(4e6, 0, 'co2', 'vapour');
% rv = 126.388 kg/m^3, v.status = 'metastable'

rm = computeDensityPengRobinson(3e6, -100, 'ch4', 'liquid');
% rm = 309.007 kg/m^3
```

- Omit the fourth argument or pass `'stable'` for the lowest Gibbs energy among mechanically stable fluid roots.
- Pass `'liquid'` or `'vapour'` (also `'vapor'`) to request a specific branch, even if metastable. This is an explicit choice of fluid state. A branch that has disappeared at its spinodal, or a forced label on an undivided fluid branch, raises `PengRobinson:BranchUnavailable`.
- The optional second output reports `phase` (`liquid`, `vapour` or `single`), `status` (`stable`, `metastable` or `tie`), `Z`, `lnPhi`, `dP_dVm`, `scaledSlope`, `nearSpinodal`, `deltaG_RT`, `gibbsTolerance`, `liquidDensity` and `vapourDensity`. Unavailable branch densities and comparisons are NaN.

## Selection and limits

The solver brackets physical roots with molar volume above the covolume on intervals where pressure decreases with molar volume. For two admissible branches it compares residual Gibbs energies using the difference in log fugacity coefficients. A positive `deltaG_RT` means that vapour has higher Gibbs energy than liquid.

At equal fugacity the endpoint densities differ. A bulk density requires a phase fraction. The default raises `PengRobinson:Coexistence` when the Gibbs difference falls within a numerical tolerance. Request the endpoints separately, retaining the pressure digits for this PR example.

```matlab
Ps = 3476745.2957924516;  % Pa, CO2 at 0 deg C
rhoL = computeDensityPengRobinson(Ps, 0, 'co2', 'liquid');  % 911.898 kg/m^3
rhoV = computeDensityPengRobinson(Ps, 0, 'co2', 'vapour');  %  97.762 kg/m^3
```

The rounded PR coefficients shift the model critical point slightly from the nominal critical constants. The function raises `PengRobinson:CriticalRegion` when double precision cannot reliably separate spinodals or resolve the density on a very flat isotherm. Other numerical failures raise `PengRobinson:NumericalRange` or `PengRobinson:UnresolvedRoot`. Input checks reject invalid pressures, temperatures, fluids and phases.

Stability here applies to the two pure-fluid branches of this PR model. It excludes solids, mixtures, phase fractions and nucleation kinetics. A different saturation pressure can change the predicted phase. For example, at 0 °C the PR saturation pressure for CO₂ is about 3.477 MPa, while the [NIST Chemistry WebBook](https://webbook.nist.gov/chemistry/fluid/) gives about 3.485 MPa. Use a suitable reference equation when physical phase identity is important.

## Regression tests and validation status

From the folder containing both functions, run the following in MATLAB.

```matlab
runPengRobinsonTests();
```

The test function compares all 1,000 PR densities on the demo grid with an independent cubic calculation. It also checks stable and metastable branches, coexistence, missing branches, critical and spinodal limits, invalid inputs and MATLAB strings. It prints `PENGROBINSON_TESTS_PASS` only after all assertions pass. The tests leave figures and files untouched and do not run the plotting script.

On 26 December 2026, all five groups in `runPengRobinsonTests` passed in an automated, AI-assisted run on MATLAB Online R2026b Update 2 (26.2.0.3468271). The run ended with `PENGROBINSON_TESTS_PASS`. The ideal gas helper and plotting script were outside its scope.

The phase-selection change, tests and documentation were prepared with AI assistance from OpenAI GPT-6.3 Astra (persistent reasoning). The maintainer has not manually validated this revision.

## References

- Peng, D. Y. and Robinson, D. B. (1976). [A New Two-Constant Equation of State](https://doi.org/10.1021/i160057a011). *Industrial & Engineering Chemistry Fundamentals*, 15(1), 59–64.
- Bell, I. H. and Deiters, U. K. (2021). [Super-Ancillary Equations for Cubic Equations of State](https://doi.org/10.1021/acs.iecr.1c00847).
