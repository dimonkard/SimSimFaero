# SimSim FAero

SimSim FAero (Simple Simulator for Aerodynamics) is a Windows desktop application intended to make preliminary aerodynamic analysis of fixed-wing UAV designs accessible to student and hobbyist engineers. It uses [AeroSandbox](https://github.com/peterdsharpe/AeroSandbox) for aircraft geometry and aerodynamic calculations, PyVista for 3D visualization, and a Qt interface for editing aircraft components.

## Features

- Build an aircraft from wings, horizontal and vertical stabilizers, fuselages, propulsors, and batteries.
- Estimate aircraft mass and center of gravity from the configured components.
- Edit component geometry and propulsion parameters, with propeller and motor data stored in SQLite.
- Save and load aircraft projects in AeroSandbox `.asb` format.
- Export aircraft geometry to STEP.
- Estimate cruise speed and thrust, or assess aerodynamic stability.

## Run from source

The source requires Windows and Python 3.12 or later. Copy `18650.png` and `propulsion_database_standalone.sqlite` from `dist/` into this project folder, beside `main.py`.

From this directory, install the pinned dependencies and start the application:

```powershell
python -m pip install -r requirements.txt
python main.py
```

The application reads and writes project and export files relative to its working directory. Keep the required image and SQLite database beside `main.py` when running from source.

## Bundled Windows build

`dist/` contains the packaged `SimSimFaero.exe` and sample aircraft files, including `YandexPlane.asb` and `YandexPlane.step`. Run `dist/SimSimFaero.exe` to use the packaged build.