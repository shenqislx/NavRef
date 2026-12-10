# Bias product validation

Real numeric rows in RealBiasSinexRegression are from public Orekit test resources:
- [code.bia](https://github.com/CS-SI/Orekit/blob/develop/src/test/resources/sinex/code.bia), blob 9902d9baccba6fc90e2a239567c5811ca4545206, CODE 30-day IGS code OSB solution, 2024 DOY 237–267; five G12 rows.
- [DLR0MGXFIN_20212740000_03L_01D_DSB_default_description.BSX](https://github.com/CS-SI/Orekit/blob/develop/src/test/resources/sinex/DLR0MGXFIN_20212740000_03L_01D_DSB_default_description.BSX), blob 7bc73df36f4de3f7f0de364eba67bbd5c69649f0; four G01 DCB rows for 2021 DOY 274.

Solution row values and native header metadata retained; estimate count reduced to retained rows. CODE reference checks and direct C1C conversion; DLR C5Q reconstructed with independent two-frequency algebra. Synthetic matching clock identities exercise the software contract only, not actual matched CLK verification. DLR is a real differential product but is not CAS. No CAS sample was obtained in this revision; actual CAS format and paired CODE/CAS CLK validation remain required. Legacy BSX variants are not supported. No assertion of physical accuracy or product-level datum compatibility from these tests.
