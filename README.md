# Ablative-Heat-Shield

This program was designed for Experimental Rocket Propulsion Labs' RPF competition at Embry-Riddle Aeronautical University, Daytona Beach to design a next-generation bipropellant rocket engine which produces 1500 lbf of thrust.

Inputs are characterized into the following categories: Mission Parameters, Materials, and CEA. All other coefficients should remain unchanged. Mission Parameters are the specific specs (burntime, optimization altitude, thrust, etc...) which your engine meets. Materials are the tested values of your ablative phenolic silica.

This program is intended to run after NASA CEA. Link included at the bottom of this file. First, You need to fine tune your CEA values, and then run this program to optimize your heat shield thickness. All inlcuded values are from my CEA of a Jet-A and LOX engine at 600 psi. 

This program uses the Bartz coefficient detailed in the attached NASA Paper to solve for the total heat transfer during the engine burn, and then solves for the thickness of the phenolic.


Thermal Shield Calculator: https://ntrs.nasa.gov/api/citations/20010038492/downloads/20010038492.pdf

CEA:                       https://www.nasa.gov/glenn/research/chemical-equilibrium-with-applications/
