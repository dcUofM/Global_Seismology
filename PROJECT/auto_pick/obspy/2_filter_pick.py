#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov 25 19:36:30 2026

@author: dcastro
"""



import numpy as np
import matplotlib.pyplot as plt
import os
import pandas as pd
import glob
from obspy import UTCDateTime
from dcUofM import create_index


def main (info,PATH="./FIG"):
    EQ = pd.read_csv(info)
    # EV_LAT = EQ['lat'].iloc[0]
    # EV_LON = EQ['lon'].iloc[0]
    EV_OT = EQ['ot'].iloc[0]
    ot_ts = UTCDateTime(EV_OT)
    # EV_DEPTH_KM = EQ['depth'].iloc[0]
    EV_ID = EQ['id'].iloc[0]
    
    
    OUT_DIR = f"{PATH}/{EV_ID}/results"
    os.makedirs(OUT_DIR, exist_ok=True)
    
    clean_fig_path = f"{OUT_DIR}/img"
    os.makedirs(clean_fig_path, exist_ok=True)

    
    csv_path =f"{OUT_DIR}/{EV_ID}_results.csv"
    df_raw = pd.read_csv(csv_path)
    if df_raw.empty:
        print(f"Skipping empty CSV: {csv_path}")
        return


    # Keep only rows that have a valid station magnitude
    df = df_raw.dropna(subset=["mag"]).copy()
    if df.empty:
        print(f"No station magnitudes found in {csv_path}")
        return
    
    
    df = df.dropna(subset=["epi_dist_km", "pick"]).copy()
    
    v = []
    t = []
    for dist, pick in zip(df['epi_dist_km'], df['pick']):
        ts = UTCDateTime(pick)
        tdiff = ts - ot_ts
        t.append(tdiff)
        vel = round(dist / tdiff, 2)
        v.append(vel)
    
    df['vel'] = v
    df['tdiff'] = t
    
    # 2. Initial linear fit
    deg = 1
    x = df['epi_dist_km'].to_numpy()
    y = df['tdiff'].to_numpy()
    
    coeffs = np.polyfit(x, y, deg)
    y_fit = np.polyval(coeffs, x)
    
    # 3. Estimate residuals and filter 2-sigma outliers
    df['res'] = y - y_fit
    sigma = df['res'].std()  # Standard deviation of residuals
    
    
    inliers = df[np.abs(df['res']) <= 1.5* sigma].copy()
    outliers = df[np.abs(df['res']) > 1.5 * sigma].copy()
    
    # 4. Refit polynomial on the cleaned inliers
    clean_coeffs = np.polyfit(inliers['epi_dist_km'], inliers['tdiff'], deg)
    
    slope, intercept = clean_coeffs[0], clean_coeffs[1]
    
    apparent_vel = 1.0 / slope
    
    print(f"total of pick {len(df)}")
    print(f"Cleaned Slope: {slope:.4f}, Intercept: {intercept:.4f}, Apparent Vel: {apparent_vel:.2f} km/s")
    print(f"Removed {len(outliers)} outliers (2σ = {2 * sigma:.2f} s)")
    print(f"total of inliers {len(inliers)}")
    
    # 5. Plot Travel-Time Fit & Velocity Histogram side-by-side
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    
    # --- Left Plot: Travel-Time Curve & Outliers ---
    ax1.scatter(inliers['epi_dist_km'], inliers['tdiff'], color="tab:blue", label="Inliers (≤ 2σ)")
    if len(outliers) > 0:
        ax1.scatter(outliers['epi_dist_km'], outliers['tdiff'], color="tab:red", marker="x", s=60, label="Outliers (> 2σ)")
    
    # Sort x for a clean trendline
    x_line = np.linspace(inliers['epi_dist_km'].min(), inliers['epi_dist_km'].max(), 100)
    ax1.plot(x_line, np.polyval(clean_coeffs, x_line), color="black", linestyle="--", 
             label=f"Fit: v = {apparent_vel:.2f} km/s")
    
    ax1.set_title("Travel-Time Fit (2σ Outliers Removed)")
    ax1.set_xlabel("Epicentral Distance (km)")
    ax1.set_ylabel("Travel Time (s)")
    ax1.legend(loc="upper left")
    ax1.grid(True, alpha=0.3)
    
    # --- Right Plot: Cleaned Velocity Histogram ---
    bin_width = 0.5
    bins = np.arange(np.floor(inliers['res'].min()), np.ceil(inliers['res'].max()) + bin_width, bin_width)

    
    ax2.hist(inliers['res'], bins=bins, edgecolor="black", alpha=0.8)
    ax2.set_title("Station Time Residual Distribution (Inliers)")
    ax2.set_xlabel("Time residual (s)")
    ax2.set_ylabel("Number of Pick")
    ax2.grid(True, alpha=0.3)
    plt.savefig(f"{OUT_DIR}/{EV_ID}_Travel_time.png")
    plt.tight_layout()
    plt.show()


    file_path = f"{OUT_DIR}/{EV_ID}_clean_results.csv"
    pd.DataFrame(inliers).to_csv(file_path, index=False)
    
    imgd = ['pick','amp']
    for imgdir in imgd:    
        imgdir_src = f"{PATH}/{EV_ID}/{imgdir}"
        
        # imgdir_clean = f"{clean_fig_path}/{imgdir}"
        imgdir_clean = f"{clean_fig_path}/IMAGENES"

   
        os.makedirs(imgdir_clean, exist_ok=True)
        
        for i in df['channel']:
            if imgdir == "pick":
                c = i[:-1]+"Z"
                img = f"{c}_pick"
            elif imgdir == "amp":
                img = f"amp_{i}"
                
            img_src = f"{imgdir_src}/{img}.png"
            img_dst = f"{imgdir_clean}/{img}.png"
            os.system(f'cp -v "{img_src}" "{img_dst}" ')
    
    img_dir = f"{clean_fig_path}/IMAGENES"
    create_index(img_dir, dashTitle="Plot Viewer")



folder = "./"
csv_files = glob.glob(os.path.join(folder, "*.csv"))

for eq in csv_files :
    main(eq)
    
