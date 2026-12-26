# Low-Dropout Regulator for a Battery-Powered IoT Sensor

A sensor node's radio draws current in bursts, which can disturb the supply. This PMOS LDO holds 1.5 V from a 1.8 V rail (after an upstream converter) for 0.1 to 10 mA loads.

**Circuit:** 5-transistor OTA error amplifier, 1200 µm / 0.2 µm PMOS pass device, 30 kΩ / 120 kΩ divider, ideal 1.2 V reference, 1 µF output capacitor with 0.3 Ω ESR.

## Results (Python solver, generic Level-1 models)
| Parameter | Target | Result |
|---|---|---|
| Output | 1.5 V | 1.499 V |
| Load regulation, 0.1 to 10 mA | – | 2.0 mV |
| Line regulation, 1.7 to 1.98 V | – | 0.07 mV |
| Load-step dip | < 100 mV | 2.7 mV |
| Phase margin, 0.1 / 1 / 10 mA | ≥ 45° | 78.5 / 72.6 / 76.9° |
| PSRR at 1 kHz | – | 76 dB |
| Total supply current excluding load | – | 60 µA |

## Design finding: stability depends on capacitor ESR
| ESR (Ω) | 0.01 | 0.1 | 0.3 | 0.6 |
|---|---|---|---|---|
| Worst phase margin (°) | 27.6 | 46.3 | 72.6 | 90.7 |

A very low-ESR (ceramic) capacitor misses the 45° target. The ESR zero supplies the missing phase, so a series resistor or internal compensation is needed.

![Loop gain](docs/loop.png)
![Load step](docs/load_step.png)

## Run
    pip install -r requirements.txt
    python src/ldo.py
    pytest -q
    cd spice && ngspice -b loop.cir && ngspice -b step.cir

## Limitations
No foundry PDK, body effect, junction capacitance, noise, corners or temperature. The reference is ideal and there is no current limit or thermal protection.

## ngspice verification (10 mA load unless noted)
| Parameter | ngspice | Python solver |
|---|---|---|
| Loop gain | 79.3 dB | 79.3 dB |
| Unity-gain frequency | 865 kHz | 865 kHz |
| Phase margin, ESR 0.3 Ω | 76.9° | 76.9° |
| Phase margin, ESR 0.01 Ω | 27.6° | 27.6° |
| Load-step dip, 0.1 to 10 mA | 2.7 mV | 2.7 mV |

Other results in this README are from the Python solver only.
