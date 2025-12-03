# Lock/Flume Water Flow Simulation

This Python project simulates water flow through a series of connected **locks or flumes**, taking into account **viscous effects**, **friction losses**, and **dynamic water levels**. The simulation can visualize both the water height and flow rate over time.

---

## Features

- Models water flow through one or multiple connected locks.
- Calculates **flow rates** using the **Colebrook equation** for turbulent friction.
- Supports **dynamic water levels**, updating heights in real-time.
- Visualizes results using **matplotlib**:
  - Water height vs. time
  - Flow rate vs. time
- Handles multiple locks in series, tracking settling times for each lock.

---

## Requirements

- Python 3.x
- NumPy
- Matplotlib

Install dependencies using pip:

```bash
pip install numpy matplotlib
