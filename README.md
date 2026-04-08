
### SCION for modeling long term climate impacts of Large Igneous Provinces

This repository contains source code for the SCION (Spatial Continuous IntegratiON) global climate-biogeochemical model, including modifications that account for solid earth degassing from LIPs and functionality to integrate the code into a Bayesian Markov chain Monte Carlo inversion routine for parameter estimation. 

The code is forked from the default SCION repository: https://github.com/bjwmills/SCION

It contains the following modifications/additions: 
- Vegetation feedbacks in the early Jurassic, as in https://github.com/ZhenXuJane/SCION_Xu2025
- An emulator for enhanced climate CO2 sensitivity (6C/doubling versus default of 3C/doubling)
- A routine for computing LIP degassing, where plume-derived CO2 is estimated from Geodynamic simulations of thermo-chemical plume ascent and melting, as described in Karlstrom et al., 2026
- Driver scripts for MCMC inversion of the Scotese et al 2021 global mean surface temperature, using the MCMC Hammer Matlab package available here https://gitlab.com/kander/mcmc_hammer

Below is documentation from the primary SCION repo. 

SCION is a mixed dimensional system with a steady state 3D interpolated climate, 2D land surface and nondimensional ocean. It runs forwards in time and computes the Earth’s major elemental cycles and surface climate. It also predicts the values of a suite of geochemical tracers to aid in hypothesis testing. 

<p align="center">
  <img src="http://bjwmills.com/wp-content/uploads/2023/09/SCION_outline.png" alt="SCION" style="width:700px;"/>
</p>

v1.3 - October 2025

<br />

### Requires MATLAB - see package requirements below:

•	M_Map plotting package: https://www.eoas.ubc.ca/~rich/map.html

•	TTCmap.m colormaps from topotoolbox: https://github.com/wschwanghart/topotoolbox/blob/master/colormaps/ttcmap.m 

<br />

### Running the model:

Calling SCION_initialise(0) runs the model and plots full output. 

Calling SCION_initialise(-1) runs model and plots only fluxes for brevity. 

<br />

### Full documentation:
For more information on model derivation and running the model, see the Guidebook in the documentation folder.

For tutorial videos see the [Earth Evolution Modelling Group code page](https://earthevolutionmodelling.com/code)

This code is free to use. The model is under continual revision/extension by my research group and collaborators. For any queries or collaboration ideas please email b.mills@leeds.ac.uk
