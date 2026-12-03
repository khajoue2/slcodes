#!/bin/sh
cd /home/farzaneh/projects/slcodes/new_checks_2026-11-21/swarm_2026-12-01/ball_n6
/home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case unc --group none --k 45 --batch 1024 --time 240 --steps 100000000 --init code_lb_unc.json --seed 1 --out runs/gpu_unc_none_k45.json | tail -n 3
/home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case h2 --group none --k 37 --batch 1024 --time 240 --steps 100000000 --init code_lb_h2.json --seed 2 --out runs/gpu_h2_none_k37.json | tail -n 3
/home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case unc --group z2b --k 23 --batch 1024 --time 180 --steps 100000000 --init code_lb_unc.json --seed 3 --out runs/gpu_unc_z2b_k23.json | tail -n 3
/home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case h2 --group z2b --k 19 --batch 1024 --time 180 --steps 100000000 --init code_lb_h2.json --seed 4 --out runs/gpu_h2_z2b_k19.json | tail -n 3
/home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case unc --group z3 --k 15 --batch 2048 --time 150 --steps 100000000 --seed 5 --out runs/gpu_unc_z3_k15.json | tail -n 3
/home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case h2 --group z3 --k 13 --batch 2048 --time 150 --steps 100000000 --seed 6 --out runs/gpu_h2_z3_k13.json | tail -n 3
/home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case h2 --group z4 --k 10 --batch 2048 --time 120 --steps 100000000 --seed 7 --out runs/gpu_h2_z4_k10.json | tail -n 3
/home/farzaneh/projects/slcodes/.venv/bin/python gpu_tabu_lb.py --case h2 --group v4 --k 10 --batch 2048 --time 120 --steps 100000000 --seed 8 --out runs/gpu_h2_v4_k10.json | tail -n 3
