#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov 25 17:33:18 2026

@author: dcastro
"""

import os
import numpy as np
import matplotlib.pyplot as plt

from obspy.signal.trigger import (
    recursive_sta_lta,
    trigger_onset,
    aic_simple
)
from obspy.signal.invsim import estimate_magnitude
from obspy.geodetics.base import gps2dist_azimuth

# import http.server
from pathlib import Path
# import socketserver
# import webbrowser

# =============================================================================
# 3. HELPER FUNCTIONS
# =============================================================================

def get_vertical_trace(stream):
    """
    Return a vertical trace for P-wave picking.

    Preference:
        Z component

    If no Z component exists, the first trace is returned.
    """

    z_traces = stream.select(component="Z")

    if len(z_traces) > 0:
        return z_traces[0]

    return stream[0]

def get_horizontal_traces(stream):
    """
    Return horizontal components.

    Accepted channel endings:
        E, N, 1, 2

    Examples:
        HHE
        HHN
        HH1
        HH2
        BHE
        BHN
        BH1
        BH2
    """

    horizontal = []

    for tr in stream:

        if not hasattr(tr.stats, "channel"):
            continue

        channel = tr.stats.channel

        if len(channel) == 0:
            continue

        component = channel[-1].upper()

        if component in ("E", "N", "1", "2"):
            horizontal.append(tr)

    return horizontal 

def get_aic_pick(trace, sta_lta_pick,AIC_PRE , AIC_POST):
    """
    Refine the STA/LTA pick using the minimum of the AIC function.

    Returns
    -------
    pref_pick : UTCDateTime
        Preferred P-wave pick.
    """

    # Define AIC search window
    w_start = max(
        trace.stats.starttime,
        sta_lta_pick - AIC_PRE
    )

    w_end = min(
        trace.stats.endtime,
        sta_lta_pick + AIC_POST
    )

    aic_window = trace.slice(w_start, w_end)

    # Not enough samples for a meaningful AIC calculation
    if aic_window.stats.npts <= 10:
        return sta_lta_pick

    # Calculate AIC function
    aic_function = aic_simple(aic_window.data)

    # Ignore NaN values
    if not np.any(np.isfinite(aic_function)):
        return sta_lta_pick

    # AIC minimum = preferred arrival
    aic_index = int(np.nanargmin(aic_function))

    pref_pick = (
        aic_window.stats.starttime
        + aic_index / aic_window.stats.sampling_rate
    )
    

    return pref_pick,aic_window,aic_function

def plot_pick(tr,cft,sta_lta_pick,preferred_pick,tr_aic,aic_curve,
        ev_time=None,
        out_dir=".",
        TRIG_ON=5
):
    """
    Plot 3-panel pick diagnostic figure:
    1. Filtered waveform with STA/LTA and AIC picks
    2. STA/LTA characteristic function
    3. AIC curve within the refinement window
    """

    has_ev_time = ev_time is not None
    ref_time = ev_time if has_ev_time else tr.stats.starttime
    
    t = tr.times(reftime=ref_time)
    
    stalta_rel_plot = sta_lta_pick - ref_time
    pick_rel_plot = preferred_pick - ref_time
    
    pick_str = preferred_pick.strftime("%H:%M:%S.%f")[:-4]
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, sharex=True, figsize=(10, 8))
    
    # Subplot 1: Waveform showing both initial STA/LTA and refined AIC picks
    ax1.plot(t, tr.data, color='black', linewidth=0.8)
    ax1.axvline(stalta_rel_plot, color='orange', linestyle='-.', linewidth=1.2, label='STA/LTA Pick')
    ax1.axvline(pick_rel_plot, color='red', linestyle='--', linewidth=1.5, label=f'AIC P-pick: {pick_str}')
    if has_ev_time:
        ax1.axvline(0, color='blue', linestyle=':', linewidth=1.0, label='Event Origin')
    ax1.set_ylabel('Amplitude')
    ax1.set_title(f"{tr.id} | Refined Pick: {pick_str}")
    ax1.legend(loc='upper right')

    # Subplot 2: STA/LTA characteristic function
    ax2.plot(t, cft, color='darkgreen', linewidth=0.8)
    ax2.axhline(TRIG_ON, color='gray', linestyle=':', linewidth=1.0, label=f'Threshold ({TRIG_ON})')
    ax2.axvline(stalta_rel_plot, color='orange', linestyle='-.', linewidth=1.2)
    ax2.axvline(pick_rel_plot, color='red', linestyle='--', linewidth=1.5)
    ax2.set_ylabel('STA/LTA')
    ax2.legend(loc='upper right')

    # Subplot 3: AIC function inside the refinement window
    if aic_curve is not None and tr_aic is not None:
        t_aic = tr_aic.times(reftime=ref_time)
        ax3.plot(t_aic, aic_curve, color='purple', linewidth=1.0, label='AIC Function')
    ax3.axvline(stalta_rel_plot, color='orange', linestyle='-.', linewidth=1.2, label='STA/LTA Pick')
    ax3.axvline(pick_rel_plot, color='red', linestyle='--', linewidth=1.5, label='AIC Minimum (Refined)')
    ax3.set_ylabel('AIC')
    ax3.set_xlabel(f'Time relative to {ref_time.isoformat()} (s)')
    ax3.legend(loc='upper right')

    plt.tight_layout()
    pick_dir = os.path.join(out_dir, "pick")
    os.makedirs(pick_dir, exist_ok=True)
    plot_file = os.path.join(pick_dir, f"{tr.id}_pick.png")
    plt.savefig(plot_file, dpi=150)
    plt.show()
    plt.close(fig)

def measure_peak_to_peak_amplitude(tr,preferred_pick,window_seconds,
        ev_time=None,
        out_dir="./"
):
    """
    Measure peak-to-peak amplitude after the preferred P pick.

    Returns
    -------
    p2p_amplitude : float or None
        Peak-to-peak amplitude in raw waveform units.
    """

    window_end = min(
        tr.stats.endtime,
        preferred_pick + window_seconds
    )

    trace_window = tr.slice(
        preferred_pick,
        window_end
    ).copy()

    if trace_window.stats.npts < 5:
        return None

    trace_window.detrend("demean")

    data = np.asarray(trace_window.data, dtype=float)

    # Remove invalid values
    valid = np.isfinite(data)

    if np.sum(valid) < 5:
        return None

    data = data[valid]

    # Maximum and minimum amplitudes
    i_max = int(np.argmax(data))
    i_min = int(np.argmin(data))

    max_amplitude = float(data[i_max])
    min_amplitude = float(data[i_min])

    # Peak-to-peak amplitude
    p2p_amplitude = max_amplitude - min_amplitude

    if p2p_amplitude <= 0:
        return None

    has_ev_time = ev_time is not None
    ref_time = ev_time if has_ev_time else tr.stats.starttime

    t = trace_window.times(reftime=ref_time)
    pick_rel_plot = preferred_pick - ref_time

    # Match peak/trough coordinates directly to the demeaned trace_window
    t_valid = t[valid]
    t_peak, y_peak = t_valid[i_max], max_amplitude
    t_trough, y_trough = t_valid[i_min], min_amplitude

    pick_str = preferred_pick.strftime("%H:%M:%S.%f")[:-4]
    fig, ax1 = plt.subplots(1, 1, figsize=(10, 4))

    # Waveform (demeaned window)
    ax1.plot(t, trace_window.data, color='black', linewidth=0.8)

    # Plot Peak and Trough points
    ax1.scatter(
        [t_peak, t_trough],
        [y_peak, y_trough],
        color='crimson',
        s=45,
        zorder=5,
        label=f'Peak & Trough (P2P = {p2p_amplitude:.2e})'
    )

    # Draw horizontal reference lines and vertical peak-to-peak span
    t_mid = 0.5 * (t_peak + t_trough)
    ax1.hlines([y_peak, y_trough], xmin=min(t_peak, t_trough), xmax=max(t_peak, t_trough),
               colors='crimson', linestyles=':', linewidth=1.0)
    ax1.annotate(
        '',
        xy=(t_mid, y_peak),
        xytext=(t_mid, y_trough),
        arrowprops=dict(arrowstyle='<->', color='crimson', lw=1.3)
    )

    # Pick & origin markers
    ax1.axvline(pick_rel_plot, color='red', linestyle='--', linewidth=1.5, label=f'AIC P-pick: {pick_str}')
    if has_ev_time:
        ax1.axvline(0, color='blue', linestyle=':', linewidth=1.0, label='Event Origin')

    ax1.set_ylabel('Amplitude')
    ax1.set_xlabel(f'Time relative to {ref_time.isoformat()} (s)')
    ax1.set_title(f"{tr.id} | P2P = {p2p_amplitude:.2e}")
    ax1.legend(loc='upper right')
    
    amp_dir = os.path.join(out_dir, "amp")
    os.makedirs(amp_dir, exist_ok=True)
    plot_file = os.path.join(amp_dir, f"amp_{tr.id}.png")
    plt.savefig(plot_file, dpi=150)
    plt.tight_layout()
    plt.show()
    
    plt.close(fig)
    
    return p2p_amplitude

def process_station(
        net,
        sta,
        st_raw,
        st_filt,
        inventory,
        EV_LAT,
        EV_LON,
        EV_DEPTH,
        EV_ID,
        STA_SEC=2,
        LTA_SEC=40,
        TRIG_ON=5,
        TRIG_OFF=1.5,
        AIC_PRE=10,
        AIC_POST=10,
        OUT_DIR=".",
        AMP_POST_SEC=120,
        mag_freq=10
):
    """
    Process one station.

    Returns
    -------
    result : dict or None
    """

    station_id = f"{net}.{sta}"

    st_station_filt = st_filt.select(
        network=net,
        station=sta
    )

    st_station_raw = st_raw.select(
        network=net,
        station=sta
    )

    if len(st_station_filt) == 0:
        print(f"[{station_id}] No filtered data.")
        return None

    if len(st_station_raw) == 0:
        print(f"[{station_id}] No raw data.")
        return None

    # Select vertical component picking

    pick_trace = get_vertical_trace(st_station_filt)

    sampling_rate = pick_trace.stats.sampling_rate

    nsta = int(STA_SEC * sampling_rate)
    nlta = int(LTA_SEC * sampling_rate)

    if nsta < 1 or nlta <= nsta:
        print(
            f"[{station_id}] Invalid STA/LTA parameters "
            f"for sampling rate {sampling_rate} Hz."
        )
        return None

    # Apply STA/LTA

    data = np.asarray(
        pick_trace.data,
        dtype=float
    )

    if len(data) < nlta:
        print(
            f"[{station_id}] Not enough samples for STA/LTA."
        )
        return None

    characteristic_function = recursive_sta_lta(
        data,
        nsta,
        nlta
    )

    triggers = trigger_onset(
        characteristic_function,
        TRIG_ON,
        TRIG_OFF
    )

    if len(triggers) == 0:
        print(
            f"[{station_id}] No STA/LTA trigger found."
        )
        return None

    # First STA/LTA trigger
    trigger_index = int(triggers[0][0])

    sta_lta_pick = (
        pick_trace.stats.starttime
        + trigger_index / sampling_rate
    )

    # Improve picking by using AIC 
    preferred_pick,aic_window,aic_function = get_aic_pick(
        pick_trace,
        sta_lta_pick,
        AIC_POST=AIC_POST,
        AIC_PRE=AIC_PRE
    )

    plot_pick(
        tr=pick_trace,
        cft=characteristic_function,
        sta_lta_pick=sta_lta_pick,
        preferred_pick=preferred_pick,
        tr_aic=aic_window,
        aic_curve=aic_function,
        out_dir=OUT_DIR,
        TRIG_ON=TRIG_ON
        )

    # Get horizontal components

    horizontal_traces = get_horizontal_traces(
        st_station_filt
    )

    if len(horizontal_traces) == 0:
        print(
            f"[{station_id}] No horizontal components found."
        )
        return None

    # Variables for best horizontal component
    max_amplitude = None
    best_trace = None

    # Measure peak to peak amplitude on each horizontal component

    for horizontal_trace in horizontal_traces:
       

        amplitude = measure_peak_to_peak_amplitude(
            horizontal_trace,
            preferred_pick,
            AMP_POST_SEC,
            out_dir=OUT_DIR
        )

        if amplitude is None:
            continue

        # Select horizontal component with largest P2P amplitude
        if (
            max_amplitude is None
            or amplitude > max_amplitude
        ):

            max_amplitude = amplitude
            best_trace = horizontal_trace

    if best_trace is None:
        print(
            f"[{station_id}] "
            f"Could not measure horizontal amplitude."
        )
        return None

    # Get station coordinates and instrument response

    try:

        coordinates = inventory.get_coordinates(
            best_trace.id,
            preferred_pick
        )

        response = inventory.get_response(
            best_trace.id,
            preferred_pick
        )

    except Exception as error:

        print(
            f"[{station_id}] "
            f"Inventory lookup failed: {error}"
        )

        return None

    station_lat = coordinates["latitude"]
    station_lon = coordinates["longitude"]

    # Estimate epicentral distance and azimuth

    epicentral_distance_m, azimuth_deg, back_azimuth_deg = (
        gps2dist_azimuth(
            EV_LAT,
            EV_LON,
            station_lat,
            station_lon
        )
    )

    epicentral_distance_km = (
        epicentral_distance_m / 1000.0
    )

    # Hypocentral distance
    hypocentral_distance_km = float(
        np.sqrt(
            epicentral_distance_km ** 2
            + EV_DEPTH ** 2
        )
    )

    # Calculate station magnitude

    try:
        station_magnitude = estimate_magnitude(
            response,
            max_amplitude,
            mag_freq,
            hypocentral_distance_km
        )

    except Exception as error:

        print(
            f"[{station_id}] "
            f"Magnitude calculation failed: {error}"
        )

        return None

    # Save and print result

    result = {

        "EV_ID": EV_ID,
        
        "station": station_id,

        "channel": best_trace.id,

        "pick": preferred_pick,

        "sta_lta_pick": sta_lta_pick,

        "aic_pick": preferred_pick,

        "lat": station_lat,

        "lon": station_lon,

        "amplitude": max_amplitude,

        "epi_dist_km": epicentral_distance_km,

        "hypo_dist_km": hypocentral_distance_km,

        "azimuth": azimuth_deg,

        "back_azimuth": back_azimuth_deg,

        "mag": float(station_magnitude)
    }
    
    print(
        f"[{station_id}] "
        f"Selected {best_trace.id} | "
        f"ML = {station_magnitude:.2f} | "
        f"Distance = {hypocentral_distance_km:.1f} km | "
        f"Azimuth = {azimuth_deg:.1f}°"
    )

    return result

def create_index(out_dir,dashTitle="Images Viewer"):


    img_dir = Path(out_dir)
    images = sorted(img_dir.glob("*.png"))
    
    if not images:
      print(f"No .png files found in {img_dir.resolve()}")
      
    else:
  
        cards_html = "\n".join(
            f"""        <div class="card">
                <div class="title">{img.name}</div>
                <a href="./{img.name}" target="_blank">
                    <img src="./{img.name}" alt="{img.name}" loading="lazy">
                    </a>
                </div>"""
            for img in images
        )
        
        html_content = f"""<!DOCTYPE html>
        <html lang="en">
        <head>
            <meta charset="UTF-8">
            <meta name="viewport" content="width=device-width, initial-scale=1.0">
            <title> {dashTitle} ({len(images)} traces)</title>
            <style>
                body {{
                    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
                    background: #121212;
                    color: #e0e0e0;
                    margin: 0;
                    padding: 20px;
                }}
                header {{
                    display: flex;
                    justify-content: space-between;
                    align-items: center;
                    margin-bottom: 20px;
                    border-bottom: 1px solid #333;
                    padding-bottom: 10px;
                }}
                input {{
                    padding: 8px 12px;
                    font-size: 14px;
                    border-radius: 6px;
                    border: 1px solid #444;
                    background: #1e1e1e;
                    color: #fff;
                    width: 260px;
                }}
                .grid {{
                    display: grid;
                    grid-template-columns: repeat(auto-fill, minmax(480px, 1fr));
                    gap: 16px;
                }}
                .card {{
                    background: #1e1e1e;
                    border: 1px solid #333;
                    border-radius: 8px;
                    padding: 10px;
                    transition: border-color 0.2s;
                }}
                .card:hover {{ border-color: #ff5252; }}
                .title {{
                    font-size: 13px;
                    font-family: monospace;
                    margin-bottom: 8px;
                    color: #bbb;
                }}
                img {{
                    width: 100%;
                    height: auto;
                    border-radius: 4px;
                    background: #fff;
                }}
            </style>
        </head>
        <body>
            <header>
                <h2>{dashTitle} ({len(images)} plots)</h2>
                <input type="text" id="filter" placeholder="Filter by station or filename..." onkeyup="filterCards()">
            </header>
            <div class="grid" id="grid">
        {cards_html}
            </div>
            <script>
                function filterCards() {{
                    const query = document.getElementById('filter').value.toLowerCase();
                    document.querySelectorAll('.card').forEach(card => {{
                        const text = card.querySelector('.title').textContent.toLowerCase();
                        card.style.display = text.includes(query) ? '' : 'none';
                    }});
                }}
            </script>
        </body>
        </html>
        """
        
        Path(f"{out_dir}/index.html").write_text(html_content, encoding="utf-8")
        print(f"Generated index.html with {len(images)} images.")
        

