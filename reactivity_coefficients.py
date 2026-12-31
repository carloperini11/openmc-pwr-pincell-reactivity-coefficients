import numpy as np
import matplotlib.pyplot as plt 
import openmc

# Radiuses and pitch
r_fuel=0.41
r_clad=0.475
pitch=1.26

def build_model(T_fuel, rho_water, enr=3.5, ppm=0.0, batches=120):

    # Selected materials
    fuel=openmc.Material(name='UO2')
    fuel.add_element('U', 1.0, enrichment=enr)
    fuel.add_element('O', 2.0)
    fuel.set_density('g/cm3', 10.4)
    fuel.temperature=T_fuel # [K]

    clad=openmc.Material(name='Zircaloy')
    clad.add_element('Zr', 1.0)
    clad.set_density('g/cm3', 6.55)
    clad.temperature=600.0 # [K]

    water=openmc.Material(name='H2O')
    water.add_element('H', 2.0)
    water.add_element('O', 1.0)
    if ppm>0:
        water.add_element('B', ppm*1e-6*18.015/10.81) # boron atoms per water molecule
    water.set_density('g/cm3', rho_water)
    water.add_s_alpha_beta('c_H_in_H2O')
    water.temperature=600.0 # [K]

    # Cells definition
    fuel_cyl=openmc.ZCylinder(r=r_fuel)
    clad_cyl=openmc.ZCylinder(r=r_clad)
    box=openmc.model.RectangularPrism(width=pitch, height=pitch, boundary_type='reflective')
    fuel_cell=openmc.Cell(fill=fuel, region=-fuel_cyl)
    clad_cell=openmc.Cell(fill=clad, region=+fuel_cyl & -clad_cyl)
    water_cell=openmc.Cell(fill=water, region=+clad_cyl & -box)

    # Simulation settings
    settings=openmc.Settings()
    settings.batches=batches
    settings.seed=42
    settings.inactive=20
    settings.particles=10000
    settings.source=openmc.IndependentSource(space=openmc.stats.Box([-r_fuel, -r_fuel, -1], [r_fuel, r_fuel, 1]))
    settings.temperature={'method': 'interpolation'}
    settings.output={'tallies': False}

    materials=openmc.Materials([fuel, clad, water])
    geometry=openmc.Geometry([fuel_cell, clad_cell, water_cell])
    return openmc.Model(geometry, materials, settings)

def run_k(T_fuel, rho_water, enr=3.5, ppm=0.0, batches=120):
    model=build_model(T_fuel, rho_water, enr, ppm, batches)
    sp_path=model.run(output=False)
    with openmc.StatePoint(sp_path) as sp:
        return sp.keff.nominal_value, sp.keff.std_dev

T_nom=900.0 # [K]
rho_nom=0.72 # [g/cm3]

# Sweep 1 (fuel temperature) 
T_fuel=np.array([600, 750, 900, 1050, 1200, 1500], dtype=float)
k_T=[]
e_T=[]
for T in T_fuel:
    k, e=run_k(T, rho_nom)
    k_T.append(k)
    e_T.append(e)
    print(f"T_fuel={T:.0f} K | k_inf={k:.5f} +/- {e:.5f}")
k_T=np.array(k_T)
e_T=np.array(e_T)

# Sweep 2 (moderator density)
rho=np.linspace(0.66, 0.76, 6) # [g/cm3]
k_rho=[]
e_rho=[]
for r in rho:
    k, e=run_k(T_nom, r)
    k_rho.append(k)
    e_rho.append(e)
    print(f"rho_water={r:.3f} g/cm3 | k_inf={k:.5f} +/- {e:.5f}")
k_rho=np.array(k_rho)
e_rho=np.array(e_rho)

def reactivity(k):
    return (k-1)/k*1e5 # [pcm]

# Coefficients (slope of the linear fit of reactivity)
fit_T=np.polyfit(T_fuel, reactivity(k_T), 1) # [pcm/K]
fit_rho=np.polyfit(rho, reactivity(k_rho), 1) # [pcm/(g/cm3)]
print(f"Doppler coefficient: {fit_T[0]:.2f} pcm/K")
print(f"Water density coefficient: {fit_rho[0]:.0f} pcm/(g/cm3)")

# Validation: Mosteller benchmark conditions at 3.1 wt% and 1400 ppm
k1, e1=run_k(600.0, 0.66, enr=3.1, ppm=1400.0, batches=520)
k2, e2=run_k(900.0, 0.66, enr=3.1, ppm=1400.0, batches=520)
alpha=(reactivity(k2)-reactivity(k1))/300 # [pcm/K]
err=np.sqrt((e1/k1**2)**2+(e2/k2**2)**2)*1e5/300 # statistical error [pcm/K]
print(f"Benchmark Doppler: {alpha:.2f} +/- {err:.2f} pcm/K (reference -2.30 +/- 0.10)")

# Graph
fig, (ax1, ax2)=plt.subplots(1, 2, figsize=(11, 4.5))
ax1.errorbar(T_fuel, reactivity(k_T), yerr=e_T/k_T**2*1e5, fmt='ro', capsize=3, label='OpenMC')
ax1.plot(T_fuel, np.polyval(fit_T, T_fuel), 'k--', label='Linear fit')
ax1.set_xlabel('Fuel temperature [K]')
ax1.set_title('Doppler effect')
ax2.errorbar(rho, reactivity(k_rho), yerr=e_rho/k_rho**2*1e5, fmt='bo', capsize=3, label='OpenMC')
ax2.plot(rho, np.polyval(fit_rho, rho), 'k--', label='Linear fit')
ax2.set_xlabel('Water density [g/cm3]')
ax2.set_title('Water density effect')
for ax in (ax1, ax2):
    ax.set_ylabel('Reactivity [pcm]')
    ax.grid(alpha=0.3)
    ax.legend()
plt.tight_layout()
plt.savefig('reactivity_coefficients.png', dpi=200)
