"""Run every experiment in order:  .venv/bin/python experiments/run_all.py"""
import e1_units, e2_energy_circle, e3_cube, e4_quantum_circle, e5_ring, e6_numerology

for mod in (e1_units, e2_energy_circle, e4_quantum_circle, e5_ring, e6_numerology):
    mod.main()
    print()
e3_cube.ledger(); e3_cube.vacuum_ladder(); e3_cube.equalise()
