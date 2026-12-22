# MRI Bloch Equations Simulation

### Overview
This project implements a Python-based simulation of proton magnetization dynamics in Magnetic Resonance Imaging (MRI), based on the Bloch equations.

### Features
- Simulation of free precession after a 90° RF pulse.
- Visualization of longitudinal relaxation (T1).
- Visualization of transverse relaxation (T2).
- Analysis of magnetic field variations (B0).
- Comparison of magnetization dynamics between two tissue models.
- 3D magnetization trajectory visualization.

### Technologies
- Python 3
- NumPy
- Matplotlib

### Installation

```bash
pip install -r requirements.txt
```

### Run the simulation

```bash
python bloch_simulation.py
```

### Scientific Background
The Bloch equations describe the evolution of nuclear magnetization under magnetic fields and relaxation effects. They are fundamental to understanding MRI signal behavior.

### Project Scope
An educational simulation using analytical expressions to illustrate free precession and relaxation phenomena in MRI.