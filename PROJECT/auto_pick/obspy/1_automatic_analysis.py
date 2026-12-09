#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  2 20:59:55 2026

@author: dcastro
"""

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov 25 14:15:27 2026

@author: dcastro

Station Magnitude Analysis
"""

from obspy import read, read_inventory
from dcUofM import process_station, create_index
import pandas as pd
import os
import glob
import json
from pathlib import Path


def main(eq):
    EQ = pd.read_csv(eq)
    EV_LAT = EQ['lat'].iloc[0]      # 39.572
    EV_LON = EQ['lon'].iloc[0]      # -119.070
    EV_DEPTH_KM = EQ['depth'].iloc[0]  # 11
    EV_ID = EQ['id'].iloc[0]
    
    OUT_DIR = f"./FIG/{EV_ID}"
    os.makedirs(OUT_DIR, exist_ok=True)
    
    MSEED_FILE = f"./{EV_ID}.mseed"
    INV_FILE = "./inventory.xml"
    print(f"Preparing data for {EV_ID}")
    
    # =============================================================================
    # READ DATA
    # =============================================================================
    
    print("=" * 70)
    print("READING WAVEFORM DATA")
    print("=" * 70)
    
    st_raw = read(MSEED_FILE)
    print(st_raw)
    
    print()
    print("=" * 70)
    print("READING INVENTORY")
    print("=" * 70)
    
    inventory = read_inventory(INV_FILE)
    print(inventory)
    
    # =============================================================================
    # CREATE FILTERED STREAM FOR PICKING
    # =============================================================================
    
    print()
    print("=" * 70)
    print("PREPARING FILTERED DATA FOR PICKING")
    print("=" * 70)
    
    # Keep the original stream untouched for amplitude measurement
    st_filt = st_raw.copy()
    
    # Basic preprocessing
    st_filt.detrend("demean")
    st_filt.detrend("linear")
    st_filt.taper(max_percentage=0.05)
    
    remove_stat = {
    "not_in_inv": [],
    "black_chan": [],
    "nyquist": [],
    "dead_chan": []}

    # Iterate over a copy of the trace list so .remove() doesn't skip elements
    for tr_stat in list(st_filt):
        tr_id = tr_stat.id
        net = tr_stat.stats.network
        sta = tr_stat.stats.station
        loc = tr_stat.stats.location
        chan = tr_stat.stats.channel
    
        # 1. Check if the trace exists in the inventory
        sub_inv = inventory.select(network=net, station=sta, location=loc, channel=chan)
        if len(sub_inv) == 0:
            st_filt.remove(tr_stat)
            print(f"Removing {tr_id}: Not found in inventory.")
            remove_stat["not_in_inv"].append(tr_id)
            continue
    
        # 2. Evaluate channel type and Nyquist frequency
        nyquist = tr_stat.stats.sampling_rate / 2.0
    
        match chan[:2]:
            case "BH" | "HH" | "EH":
                f_params = FILTER_PARAMS[chan[:2]]
                fmin = f_params["freqmin"]
                fmax = f_params["freqmax"]
    
                if nyquist <= fmax:
                    st_filt.remove(tr_stat)
                    print(f"Removing {tr_id}: Nyquist ({nyquist} Hz) is too low for {fmax} Hz.")
                    remove_stat["nyquist"].append(tr_id)
                else:
                    # Apply channel-specific bandpass filter ONLY for phase picking
                    tr_stat.filter(
                        "bandpass",
                        freqmin=fmin,
                        freqmax=fmax,
                        corners=4,
                        zerophase=True
                    )
            case _:
                st_filt.remove(tr_stat)
                print(f"Removing black channel: {sta}.{chan}")
                remove_stat["black_chan"].append(tr_id)


    # =============================================================================
    # IDENTIFY STATIONS
    # =============================================================================
    
    stations = sorted(
        {
            (tr.stats.network, tr.stats.station)
            for tr in st_filt
        }
    )
    
    print()
    print("=" * 70)
    print(f"FOUND {len(stations)} STATIONS")
    print("=" * 70)
    
    for net, sta in stations:
        print(f"  {net}.{sta}")
    
    # =============================================================================
    # PROCESS EACH STATION
    # =============================================================================
    
    results = []
    
    print()
    print("=" * 70)
    print("PROCESSING STATIONS")
    print("=" * 70)
    
    for net, sta in stations:
        result = process_station(
            net,
            sta,
            st_raw,
            st_filt,
            inventory,
            EV_LAT,
            EV_LON,
            EV_DEPTH_KM,
            EV_ID,
            STA_SEC=STA_SEC,
            LTA_SEC=LTA_SEC,
            TRIG_OFF=TRIG_OFF,
            TRIG_ON=TRIG_ON,
            AIC_POST=AIC_POST,
            AIC_PRE=AIC_PRE,
            OUT_DIR=OUT_DIR,
            AMP_POST_SEC=AMP_POST_SEC,
            mag_freq=MAG_FREQ
        )
    
        if result is not None:
            results.append(result)
    
    # =============================================================================
    # CHECK RESULTS
    # =============================================================================
    
    if len(results) == 0:
        raise RuntimeError(
            "No valid station magnitudes were calculated.\n"
            "Check:\n"
            "  - STA/LTA thresholds\n"
            "  - waveform data\n"
            "  - station channels\n"
            "  - Inventory XML\n"
            "  - event coordinates\n"
            "  - instrument responses"
        )
    
    RESULT_DIR = f"{OUT_DIR}/results"
    os.makedirs(RESULT_DIR, exist_ok=True)
    if SAVE_RESULTS:
        file_path = f"{RESULT_DIR}/{EV_ID}_results.json"
        with open(file_path, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=4, default=str)
        RESULT_DIR = f"{OUT_DIR}/results"
        
    os.makedirs(RESULT_DIR, exist_ok=True)
    if SAVE_RESULTS and results:
        file_path = f"{RESULT_DIR}/{EV_ID}_results.csv"
        pd.DataFrame(results).to_csv(file_path, index=False)

        
    target_path = Path(OUT_DIR)
    dir_paths = [entry for entry in target_path.iterdir() if entry.is_dir()]

    for img_dir in dir_paths:
        print(img_dir)
        if "amp" in img_dir.name.lower():
            create_index(img_dir, dashTitle="Peak to Peak amplitude Viewer")
        elif "pick" in img_dir.name.lower():
            create_index(img_dir, dashTitle="Picking Viewer")
        else:
            create_index(img_dir)


# =============================================================================
# 1. INPUT FILES AND EVENT PARAMETERS
# =============================================================================

SAVE_RESULTS = True

# =============================================================================
# 2. PROCESSING PARAMETERS
# =============================================================================

# -------------------------------------------------------------------------
# Bandpass filter dictionary used ONLY for phase picking
# -------------------------------------------------------------------------
FILTER_PARAMS = {
    "BH": {"freqmin": 0.1, "freqmax": 5.0},
    "HH": {"freqmin": 0.5, "freqmax": 20.0},
    "EH": {"freqmin": 5.0, "freqmax": 10.0},
}

# -------------------------------------------------------------------------
# STA/LTA parameters
# -------------------------------------------------------------------------
STA_SEC = 1.0
LTA_SEC = 20.0

TRIG_ON = 10.0
TRIG_OFF = 1.5

# -------------------------------------------------------------------------
# AIC refinement window around the STA/LTA pick
# -------------------------------------------------------------------------
AIC_PRE = 10.0
AIC_POST = 10.0

# -------------------------------------------------------------------------
# Horizontal amplitude measurement window
# -------------------------------------------------------------------------
AMP_POST_SEC = 120.0

MAG_FREQ = 0.2

folder = "./"
csv_files = glob.glob(os.path.join(folder, "*.csv"))

for eq in csv_files:
    main(eq)
