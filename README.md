# Battery Management Monitor (simulation)
Run: `pip install numpy matplotlib`, then `python bms.py` and `python test_bms.py`.

- Model: each cell is OCV(SoC) + R0 + one RC pair; 13 cells in series.
- Estimators: voltage lookup, coulomb counting, extended Kalman filter.
- Protection: voltage, current and temperature faults; balancing above 30 mV.
- BOM: fill bom.csv with real supplier quotes.

Limits: simulated data only; the filter uses the same model that generates the data,
so its accuracy is optimistic; cell values are assumed; no hardware.
Next step: test on public CALCE or NASA cell data.
