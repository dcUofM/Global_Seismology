import matplotlib.pyplot as plt

import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.mpl.gridliner import LONGITUDE_FORMATTER, LATITUDE_FORMATTER
import warnings

warnings.filterwarnings('ignore')

csv_filename = 'sismos_aprobados_control_calidad.csv'

th={"lat_e":5,
        "long_e":5,
        "h_e":5,
        "dp_e":5,
        "nst":6,
        "rms":1,
        "gap":150,
	"depth":10
}
# =====================================================
# 1. CARGA Y LIMPIEZA DE DATOS
# =====================================================

def load_and_clean_data(file_path):
    """
    Carga el archivo CSV, limpia los datos y convierte las columnas num  ricas.
    """
    # Leer el archivo
    df = pd.read_csv(file_path)
    
    # Limpiar nombres de columnas (remover espacios)
    df.columns = df.columns.str.strip()
    
    # Funci  n para limpiar valores num  ricos con espacios
    def clean_numeric(val):
        if isinstance(val, str):
            # Remover espacios y convertir a float
            val = val.strip()
            if val == '' or val == '-':
                return np.nan
            try:
                return float(val)
            except:
                return np.nan
        return val
    
    # Columnas num  ricas a procesar
    numeric_cols = ['latitude', 'longitude', 'DEPTH', 'MAG', 'ML', 'MC', 'MW', 'NST', 'RMS', 'GAP',
                    'lat_e', 'long_e', 'dp_e']
    
    for col in numeric_cols:
        if col in df.columns:
            df[col] = df[col].apply(clean_numeric)
    
    # Convertir OT a datetime, manejar fechas inv  lidas
    df['OT'] = pd.to_datetime(df['OT'], errors='coerce')
    
    # Remover filas con fechas inv  lidas (como 1969-12-31)
    df = df.dropna(subset=['OT'])
    
    # Remover filas donde latitud o longitud sean NaN
    df = df.dropna(subset=['latitude', 'longitude'])
    df.loc[:,'h_e'] = df[['lat_e','long_e']].mean(axis=1)
    return df

# =====================================================
# 2. APLICAR FILTROS DE CONTROL DE CALIDAD
# =====================================================

def apply_quality_filters(df):
    """
    Aplica los filtros de calidad:
    - NST > 10
    - RMS < 1
    - GAP < 150
    - lat_e < 10, long_e < 10, dp_e < 10
    """
    # Crear una copia para no modificar el original
    df_filtered = df.copy()
    
    # Aplicar filtros
    mask = (
        (df_filtered['NST'] > th["nst"]) &
        (df_filtered['RMS'] < th["rms"]) &
        (df_filtered['GAP'] < th["gap"]) &
#        (df_filtered['lat_e'] < th["lat_e"]) &
#        (df_filtered['long_e'] < th["long_e"]) &
        (df_filtered['h_e'] < th["h_e"]) &
        (df_filtered['dp_e'] < th["dp_e"]) &
        (df_filtered['DEPTH'] < th["depth"])
    )
    
    df_filtered = df_filtered[mask]
    df_filtered.loc[:,'h_e'] = df_filtered[['lat_e','long_e']].mean(axis=1)
    df_filtered.to_csv(csv_filename, index=False)
    df=df_filtered

# This gives you count, mean, std, min, 25%, 50% (median), 75%, and max
    print("--- General Summary Statistics ---")
    print(df.describe())
    print("\n--- Specific Earthquake Metrics ---")
    print(f"Min Magnitude& {df['MAG'].min():.1f}\\ \hline")
    print(f"Max Magnitude& {df['MAG'].max():.1f}\\ \hline")
    print(f"Average Magnitude& {df['MAG'].mean():.1f}\\ \hline")
    print(f"Maximum Depth&     {df['DEPTH'].max():.2f} km\\ \hline")
    print(f"Average Depth&     {df['DEPTH'].mean():.2f} km\\ \hline")

    print(f"Average Depth error&     {df['dp_e'].mean():.2f} km\\ \hline")
    print(f"Average Horizontal error&     {df['h_e'].mean():.2f} km\\ \hline")

    print(f"Max NST per EQ.&     {df['NST'].max():.0f}\\ \hline")
    print(f"Average NST&     {df['NST'].mean():.0f}\\ \hline")

    print(f"Min GAP per EQ.&     {df['GAP'].max():.0f}\\ \hline")
    print(f"Average GAP&     {df['GAP'].mean():.0f} \\ \hline")

    print(f" ^|^e Datos guardados en '{csv_filename}'")
    print(f"   Total de registros: {len(df_filtered)}")
    return df_filtered



# =====================================================
# 5. HISTOGRAMAS DE PARÁMETROS
# =====================================================

def create_histograms(df_all, df_passed):
    """
    Crea histogramas comparativos para cada parámetro.
    """
    params = {
        'GAP': 'Azimutal GAP',
        'h_e': 'Horizontal Error (km)',
        'dp_e': 'Depth Error (km)',
        'NST': 'Number of stations',
        'MAG': 'Magnitude',
        'DEPTH': 'Depth'
    }
    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    axes = axes.flatten()
    
    for i, (col, label) in enumerate(params.items()):
        ax = axes[i]
        
        # Histograma de todos los sismos
        ax.hist(df_all[col].dropna(), bins=30, alpha=0.5, 
               color='gray', label='All eq,', density=True)
        
        # Histograma de sismos aprobados
        ax.hist(df_passed[col].dropna(), bins=20, alpha=0.7, 
               color='green', label='Selected', density=True)
        
        # Línea del umbral
        if col == 'NST':
            ax.axvline(x=th["nst"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold > ')
        elif col == 'DEPTH':
            ax.axvline(x=th["depth"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold < ')
        elif col == 'GAP':
            ax.axvline(x=th["gap"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold <')
        elif col in 'lat_e':
            ax.axvline(x=th["lat_e"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold <')
        elif col in 'h_e':
            ax.axvline(x=th["h_e"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold <')
        elif col in 'long_e':
            ax.axvline(x=th["long_e"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold < ')
        elif col in 'dp_e':
            ax.axvline(x=th["dp_e"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold < ')
        
        ax.set_xlabel(label, fontsize=10)
        ax.set_ylabel('Frequency', fontsize=10)
        ax.set_title(f'Distribution : {label}', fontsize=12, fontweight='bold')
        ax.legend(loc='upper right', fontsize=8)
        ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig('histogramas_parametros.png', dpi=150, bbox_inches='tight')
    print("✅ Histogramas guardados como 'histogramas_parametros.png'")

    return fig

def create_histograms_errors(df_all, df_passed):
    """
    Crea histogramas comparativos para cada parámetro.
    """
    params = {
        'GAP': 'Azimutal GAP',
        'h_e': 'Horizontal Error (km)',
        'dp_e': 'Depth Error (km)'
    }

    fig, axes = plt.subplots(1, 3, figsize=(16, 10))
    axes = axes.flatten()
    
    for i, (col, label) in enumerate(params.items()):
        ax = axes[i]
        
        # Histograma de todos los sismos
        ax.hist(df_all[col].dropna(), bins=30, alpha=0.5, 
               color='gray', label='All eq,', density=True)
        
        # Histograma de sismos aprobados
        ax.hist(df_passed[col].dropna(), bins=20, alpha=0.7, 
               color='green', label='Selected', density=True)
        
        # Línea del umbral
        if col == 'NST':
            ax.axvline(x=th["nst"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold > ')
        elif col == 'DEPTH':
            ax.axvline(x=th["depth"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold < ')
        elif col == 'GAP':
            ax.axvline(x=th["gap"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold <')
        elif col in 'dp_e':
            ax.axvline(x=th["dp_e"], color='green', linestyle='--', alpha=0.7, 
                      linewidth=2, label='Threshold < ')
        
        ax.set_xlabel(label, fontsize=10)
        ax.set_ylabel('Frequency', fontsize=10)
        ax.set_title(f'Distribution : {label}', fontsize=12, fontweight='bold')
        ax.legend(loc='upper right', fontsize=8)
        ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig('histogramas_qc.png', dpi=150, bbox_inches='tight')
    print("✅ Histogramas guardados como 'histogramas_parametros.png'")

    return fig




df_all=load_and_clean_data(sys.argv[1])
df=apply_quality_filters(df_all)

create_histograms(df_all, df)
#create_histograms_errors(df_all, df)


# Set up a 2x2 grid for your Quality Control dashboard
fig, axs = plt.subplots(2, 2, figsize=(14, 10), sharex=False, sharey=False)
fig.suptitle("Earthquake Catalog Quality Control", fontsize=16, fontweight='bold')

# --- Plot 1: NST vs GAP (Colored by Magnitude) ---
sc1 = axs[0, 0].scatter(df['NST'], df['GAP'], c=df['MAG'], cmap='viridis', alpha=0.6, edgecolors='none')
axs[0, 0].set_xlabel("Number of Stations (nst)")
axs[0, 0].set_ylabel("Azimuthal Gap (degrees)")
axs[0, 0].grid(True, linestyle='--', alpha=0.5)
# Add a threshold line for poor network coverage
#axs[0, 0].axhline(y=180, color='r', linestyle=':', label='Poor Geometry Threshold')

# --- Plot 2: NST vs RMS (Colored by Magnitude) ---
axs[0, 1].scatter(df['NST'], df['RMS'], c=df['MAG'], cmap='viridis', alpha=0.6)
axs[0, 1].set_xlabel("Number of Stations (nst)")
axs[0, 1].set_ylabel("RMS Residual (seconds)")
axs[0, 1].grid(True, linestyle='--', alpha=0.5)

# --- Plot 3: Distance to Nearest Station vs Depth Error ---
axs[1, 0].scatter(df['DEPTH'], df['dp_e'], c=df['MAG'], cmap='viridis', alpha=0.6)
axs[1, 0].set_xlabel("Depth (km)")
axs[1, 0].set_ylabel("Vertical/Depth Error (km)")
axs[1, 0].grid(True, linestyle='--', alpha=0.5)


# --- Plot 4: RMS vs Location Error ---
axs[1, 1].scatter(df['RMS'], df['lat_e'], c=df['MAG'], cmap='viridis', alpha=0.6)
axs[1, 1].set_xlabel("RMS Residual (seconds)")
axs[1, 1].set_ylabel("Horizontal Error (km)")
axs[1, 1].grid(True, linestyle='--', alpha=0.5)

# Add a unified colorbar on the side for Magnitude context
cbar_ax = fig.add_axes([1, 0.15, 0.02, 0.7])
cbar = fig.colorbar(sc1, cax=cbar_ax)
cbar.set_label('Magnitud', rotation=270, labelpad=15, fontweight='bold')

plt.subplots_adjust(right=0.90, hspace=0.3, wspace=0.25)
#plt.show()
plt.tight_layout()
plt.savefig('eq_qc.png', dpi=150, bbox_inches='tight')
print(" png created")
