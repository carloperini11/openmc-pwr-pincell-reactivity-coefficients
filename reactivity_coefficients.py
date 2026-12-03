import numpy as numpy
import matplotlib.pyplot as plt 
import openmc

# Radiuses and pitch
r_fuel=0.41
r_clad=0.475
pitch=1.26

def build_model(T_fuel, rho_water):

    # Selected materials
    fuel=openmc.Material(name='UO2')
    fuel.add_element('U', 1.0, enrichment=3.5)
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
    water.set_density('g/cm3', rho_water)
    water.add_s_alpha_beta('c_H_in_H2O')
    water.temperature=600.0 # [K]

    # Cells definition
    fuel_cyl=openmc.ZCylinder(r=r_fuel)
    clad_cyl=openmc.ZCylinder(r=r_clad)
    box=openmc.model.RectangularPrism(width=pitch, height=pitch, boundary_type='reflective')
    fuel_cell=openmc.Cell(fill=fuel, region=-fuel_cyl)
    clad_cell=openmc.Cell(fill=clad, region=+fuelcyl & -clad_cyl)
    water_cell=openmc.Cell(fill_water, region=+clad_cyl & -box)

    # Simulation settings
    settings=openmc.Settings()
    settings.batches=120
    settings.inactive=20
    settings.particles=10000
    settings.surce=openmc.IndipendentSource(space=openmc.stats.Box([-r_fuel, -r_fuel, -1], [r_fuel, r_fuel, 1]))
    settings.temperature={'method': 'interpolation'}
    settings.output={'tallies': False}

    materials=openmc.Material([fuel, clad, water])
    geometry.openmc.Geometry([fuel_cell, clad_cell, water_cell])
    return opnemc.Mode(geometry, materials, settings)


