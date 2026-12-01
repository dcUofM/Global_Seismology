#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 19:23:26 2026

@author: dcastro
"""

import matplotlib.pyplot as plt
import numpy as np
from DcGsUofM import Herglotz_Wiechert as HW


### 0 FOR PRINTOUT VALUES (ONLY) NO PLOTS
### 1 FOR SIMPLE PLOT
### 2 FOR FANCY PLOT

analysis = 2


r0 = 6371  # Earth's radius in km
CSV = "table1.csv"

#####
# Load data from CSV using NumPy
delta_deg, T_sec, p_s_rad = np.loadtxt(
    CSV, delimiter=",", skiprows=1, unpack=True)


def vel_prof():
        results = []
                   
        for i in range(len(delta_deg)):
            I,r1,v1,depth=HW(i, delta_deg , p_s_rad, r0 , show=False)
            results.append((depth,v1))
        
        
        depths, velocities = np.array(results).T
        return depths , velocities
    
    
def main(analysis):
    match analysis:
        case 0:
            # Command line output
            target_deg = 30
            idx = np.where(delta_deg == target_deg)[0][0]
            I , r1 , v1 ,depth = HW(idx, delta_deg, p_s_rad, r0,show=True)
            
            print(f"\nResults for Delta_1 = {target_deg} deg ")
            print(f"Radius (r1):     {r1:.2f} km")
            print(f"P-velocity (v1): {v1:.2f} km/s")
            print(f"Depth: {depth:.2f} km\n")
    
        case 1:
            # Simple Plot Velocity vs. Depth
            depths, velocities = vel_prof()
            plt.figure(figsize=(7, 5))
            plt.plot(velocities, depths, marker="o", linestyle="-", color="navy")
            plt.gca().invert_yaxis()
            plt.xlabel("P-Wave Velocity vp (km/s)")
            plt.ylabel("Depth (km)")
            plt.title("Herglotz-Wiechert Velocity-Depth Profile")
            plt.grid(True, linestyle="--", alpha=0.6)
            plt.tight_layout()
            plt.show()
    
    
        case 2:
            # Fancy Plot Velocity vs. Depth
            depths, velocities = vel_prof()
            premr ,premv = np.loadtxt(
                'prem.csv', skiprows=1, unpack=True)
            
            premr_r0 = r0 - premr
            
            fig, ax = plt.subplots(figsize=(8, 6))
            ax.plot(
                velocities,
                depths,
                marker="o",
                linestyle="-",
                color="navy",
                label="Herglotz-Wiechert Inversion",
            )
            
            # --- 1. Shade Major Earth Layers ---
            ax.axhspan(0, 35, color="#964B00", alpha=0.35)  # Crust
            ax.axhspan(35, 410, color="#fde4cf", alpha=0.35)  # Upper Mantle
            ax.axhspan(410, 660, color="#ffcfd2", alpha=0.35)  # Transition Zone
            ax.axhspan(660, 1700, color="#cfbaf0", alpha=0.25)  # Lower Mantle
            
            # --- 2. Add Horizontal Boundary Lines & Labels ---
            boundaries = [
                (35, "Moho (~35 km)"),
                (410, "Discontinuity"),
                (660, "Discontinuity"),
            ]
            for z_bound, label in boundaries:
              if "Moho" in label:
                  dtext = 11
              else:
                  dtext = 6
                  
              ax.axhline(z_bound, color="dimgray", linestyle="--", linewidth=1.1, alpha=0.8)
              ax.text(
                  dtext,
                  z_bound - 18,
                  label,
                  fontsize=9,
                  color="dimgray",
                  fontweight="bold",
              )
            
            # Add Layer Region Titles on the Left Side
            ax.text(10, 20, "CRUST", fontsize=9, color="#000000", alpha=0.85)
            
            ax.text(5.65, 220, "UPPER MANTLE", fontsize=9, color="#8c5a2b", alpha=0.85)
            ax.text(
                5.65, 540, "TRANSITION ZONE ", fontsize=9, color="#9e2a2b", alpha=0.85
            )
            ax.text(5.65, 1150, "LOWER MANTLE", fontsize=9, color="#4a306d", alpha=0.85)
            
            # --- 3. Highlight Verification Points (Delta = 30 deg & 60 deg) ---
            # Index 15 is 30 deg, Index 30 is 60 deg
            for idx, deg in [(1,"2"),(15, "30"), (30, "60")]:
              ax.plot(velocities[idx], depths[idx], marker="o", markersize=8, color="crimson")
              ax.annotate(
                  f"Δ={deg} ,{velocities[idx]:.2f} km/s, {depths[idx]:.0f} km",
                  xy=(velocities[idx], depths[idx]),
                  xytext=(velocities[idx] -2.5, depths[idx] +20),
                  arrowprops=dict(arrowstyle="->", color="crimson", lw=1),
                  fontsize=8.5,
                  color="crimson",
                  fontweight="bold",
              )
            
            ax.plot(premv, premr_r0,
                color='green',      
                marker='o',        
                linestyle='--',    
                linewidth=0.5,
                label="PREM $V_p$",alpha=0.2)


            # Formatting
            ax.set_ylim(1680, -30)  # Invert y-axis with slight padding at top and bottom
            ax.set_xlim(5.5, 12.8)
            ax.set_xlabel("P-Wave Velocity $v_p$ (km/s)", fontsize=11)
            ax.set_ylabel("Depth (km)", fontsize=11)
            ax.set_title(
                "Herglotz-Wiechert Velocity-Depth Profile", fontsize=13, fontweight="bold"
            )
            ax.legend(loc='best') 

            ax.grid(True, linestyle=":", alpha=0.5)
            plt.tight_layout()
            plt.show()


main(analysis)