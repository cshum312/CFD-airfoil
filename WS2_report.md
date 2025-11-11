# Group C Worksheet 2 - CFD Practical Course

## Assignment Brief

This assignment aims to simulate a different geometry cases related to Navier Stoke Equation and Energy function, including Plane shear flow,
flow over a step, karman vortex, fluid trap, natural convection and Rayleigh-Bénard Convection

## Plane shear flow
In this case we simulate fluid motion along a channel with non slip wall, UIN = 1.0, UI = 1.0 and VI = 0.0, nu=0.1.
below figures show our simulation result. 
<div style="text-align: center;">
  <img src="images/ws2/planeshear_pressure.png" width="400" />
  <p><em>simulation result of the pressure of planeshear case</em></p>
</div>
The pressure distribution shows an approximately constant linear decrease from 1 to 0 along the x-direction in the channel. This 
resembles the pressure gradient in Poiseuille flow, where flow is driven by a fixed pressure drop. However, the key difference 
is that in our case, the flow is driven by a constant inlet velocity (kinematic forcing) rather than a constant pressure difference (dynamic forcing).

We then approximate the pressure gradient by -1/10 = -0.1, where 10 is the length of channel in x direction. Applying the analytic 
solution of Poiseuille Flow
`u(y) = -(1 / (2μ)) (dp/dx) · y (y - h)`
and plot it out, we can compare our simulation result and analytic solution of Poiseuille Flow from following pictures:
<div style="text-align: center;">
  <img src="images/ws2/planeshear_simulation.png" width="400" />
  <img src="images/ws2/planeshear_ana_ytic.png" width="400" />
  <p><em>simulation(left) and analytical solution(right) of velocity in planeshear case</em></p>
</div>
The figures indicate good agreement of the analytical solution away from the left boundary. We can observe that the maximum of
velocity occurs in the middle of the channel, which is both about 0.15 from simulation and analytical result.
Also, the stream lines are straight forward along the channel. 
However, near the left boundary, the streamlines and velocity deviate from the analytical solution. 
We attribute this phenomenon to the following reasons:

1. Boundary Condition: for the non-slip boundary condition, the velocity needs to be zero near the contact surface between the fluid and the pipe.
This will lead to the distortio of the stream line near the inlet of flow.

2. abrupt change and insufficient of the grid resolution may cause discrepency
In addition, we can see that there are singularities in pressure distribution near the left corner, and we guess this sort of oscillation
may be caused by the abrupt change of velocity due to the boundary condition we apply. 



## Flow over a Step 
In this case we discuss the flow with constant velocity from left (UI=1) passing through channel with a step. It is a backward facing step flow
probelm. When the Reynolds number, as defined as $$
Re = \frac{\rho \cdot v \cdot L}{\mu} 
$$
where  $\rho$ is fluid density, v is defined as the inlet velocity, L is defined as the height of step size in backward facing step problem, 
$\mu$ is the dynamic viscosity. 
in the given case from the worksheet, $L = 0.8, v = 1.0, \rho = 1.0, \mu = 0.001$, the Reynolds number(Re) is then equal to 800. 

<div style="text-align: center;">
  <img src="images/ws2/BFS_dt0.05.png" width="400" />
  <img src="images/ws2/BFS_0.512.png" width="400" />
  <p><em>simulation result of different viscosity: 0.001(Re=800, left), 0.512(Re=1.5625, right)</em></p>
</div>

The results demonstrate a clear dependence of vortex formation on the Reynolds number (Re). Key observations include:

**High-Re Flow (Re = 800):**
A prominent vortex forms near the step.
This aligns with expectations, as lower viscosity (high Re) reduces momentum damping, allowing instabilities to grow more easily.

**Low-Re Flow (Re = 1.5625, achieved by increasing viscosity to ν = 0.512):**
No visible vortex develops.
Higher viscosity suppresses flow separation by enhancing diffusive momentum transfer, stabilizing the flow.

Physical Interpretation:
At low viscosity (high Re), fluid motion is less restrained by viscous forces, promoting inertial effects and chaotic behavior conducive to vortex formation.
At high viscosity (low Re), viscous dissipation dominates, damping perturbations and preventing flow separation.  

<div style="text-align: center;">
  <img src="images/ws2/BFS_0.0005.png" width="400" />
  <img src="images/ws2/BFS_0.0000625.png" width="400" />
  <p><em>simulation result of different viscosity: 0.0005(Re=1600, left), 0.0000625(Re = 12800, right)</em></p>
</div>

As the Reynolds number (Re) is increased to even higer regime (Re = 12,800, ν = 0.0000625), 
vortex formation becomes more pronounced. Not only the primary vortex enlarges near the step,
but also a secondary vortex emerges near the top wall of the channel, 
indicating stronger inertial effects and flow separation at very low viscosities.

## Karman Vortex
When the flow pass through tilted plate in a 2D channel, Karman vortex, a repeating pattern of swirling
vortices, will be generated.

The flow simulations reveal distinct vortex dynamics behind the tilted plate:

<div style="text-align: center;">
  <img src="images/ws2/karman_vortex.png" height="200" />
  <img src="images/ws2/karman_vortex_P.png" height="200" />
  <p><em>Velocity magnitude(left) and pressure(right) distribution of karman_vortex</em></p>
</div> 

We can observe that the swirling vortices form behind the plate, while a high-pressure region develops upstream of the obstacle.
A vortex street emerges only within a specific range of Reynolds numbers (Re), typically larger or equal to 90[^1].

For the given parameters (U₀ = 1.0, *h* ≈ 0.75, ν = 0.001), the Reynolds number is: `Re = (U₀ · h) / ν`, where U₀= 1.0, h= height of tilted plane obstacle ≈ 0.75, ν=0.001,
the Reynolds Number is then calculated as 750, which is above the threshold value(90) specified in the literature. Thus we can see the vortex form.

If we reduce the Reynolds number by increaing ν to 0.01, which leads to Reynolds number=75, we can not see the vortex form in the channel,
as shown in the figure below.
<div style="text-align: center;">
  <img src="images/ws2/karman_vortex_nu0.01.png" width="400" />
  <p><em>Velocity magnitude distribution when Reynolds number=75</em></p>
</div>
[^1] https://en.wikipedia.org/wiki/K%C3%A1rm%C3%A1n_vortex_street


# Energy Transport
In the following cases, we consider the fluid heat transfer with gravity.
We consider the buoyancy, which is the force exerted by a fluid due to weight differences caused by gravity and 
density differnce induced by temperature gradient.
It is a key driver of convection when the temperature gradient exist in fluid. The cold fluid possess higher 
density while hot fluid possess lower density. As the result vortex will form, the hot fluid rise and cold 
fluid drop because of their differnce in density. 

There is a crucial number for analyzing heat convection as following cases, the Rayleigh number
The **Rayleigh Number** (\(Ra\)) is defined as:

`Ra = (g * β * ΔT * L³) / (ν * α)`  

where:  
- `g` = gravitational acceleration  
- `β` = thermal expansion coefficient  
- `ΔT` = temperature difference  
- `L` = characteristic length  
- `ν` = kinematic viscosity (`μ/ρ`)  
- `α` = thermal diffusivity  

The Rayleigh number measure the vicous dampimg  force opposed the natual convection caused by the gravity. 
High Rayleigh number means the vicous damping  force will weakly formed, which means
the fluid is strongly constrained by each other and extert stronger vicous damping  force.

Thus convection becomes intense at high Rayleigh numbers, while only weak convection develops at low Rayleigh numbers,
or even not forming.

## Fluid Trap
In this case we consider a "z shaped" channel lying horizontally with T=0.5 on the left boundary and T=-0.5 on the 
right boundary. 

<div style="text-align: center;">
  <img src="/images/ws2/FluidTrap_withstreamline.png" height="200" /> 
  <img src="/images/ws2/FluidTrap_noGrav.png" height="200" />
  <p><em>Streamline Temperature Distribution of fluid trap with gravity(left) and without gravity(right)</em></p>
</div>
The simulation results demonstrate the critical role of gravity in natural convection:
**With Gravity:**
A clear natural convection pattern forms in the channel due to density variations induced by the temperature gradient.
This occurs because colder (denser) fluid sinks while warmer (less dense) fluid rises under gravitational influence.

**Without Gravity (g set to 0):**
No convection develops, as buoyancy forces are absent.
Heat transfer occurs solely through conduction and diffusion.

The following simulations reveal a clear dependence of convection behavior on the Rayleigh number (Ra), 
which we varied by adjusting the thermal expansion coefficient (β):

<div style="text-align: center;">
  <img src="images/ws2/FluidTrap_beta0.0002.png" width="400" /> 
  <img src="images/ws2/FluidTrap_beta0.007.png" width="400" />
  <p><em>Streamline Temperature Distribution of fluid trap with beta equals to 0.0002(left) and 0.007(right)</em></p>
</div>

**Weak Convection (β = 0.0002):**
Ra ≈ 3.1% of the baseline case
Results in mild convection patterns
Flow remains stable and orderly

**Strong Convection (β = 0.007):**
Ra ≈ 11× the baseline value
Generates chaotic convection patterns
However seems exhibits numerical instability in the solution

## Natural Convection
In this case we consider a cavity with T=1 on the left boundary and T=0 on the right boundary. There are insulated arch
wall on the top right and bottom right corners of the cavity.
Similar to the previous case we can observe convection induced by the buoyancy. 

<div style="text-align: center;">
  <img src="images/ws2/natural_convection.png" width="400" />
  
  <p><em>Velocity magnitude distribution of natural_convection</em></p>
</div>

## Rayleigh-Bénard Convection
The Rayleigh-Bénard Convection is natural convection generated among the top and bottom template with different temperature.
Its characteristic can still be discribed by Rayleigh Number, which is defined as:

`Ra = (g * β * ΔT * L³) / (ν * α)` 
where:  
- `g` = gravitational acceleration  
- `β` = thermal expansion coefficient  
- `ΔT` = temperature difference between the top and bottom template
- `L` =  the height of the container
- `ν` = kinematic viscosity (`μ/ρ`)  
- `α` = thermal diffusivity  

In out setup, `g`=9.8, `β`= 0.00179, `ΔT`=3.58, `L`=1, `ν`=0.0296, `α`=0.00000237,
thus the Rayleigh number is calculated as 895204.128

<div style="text-align: center;">
  <img src="images/ws2/Rayleigh.png" width="400" />
  <p><em>Simulation result of Rayleigh-B´enard Convection</em></p>
</div>

At the critical Rayleigh number of 1708, convective instability begins, leading to the formation of convection cells,. [^2]
The Rayleigh number of the given baseline case is equal to 895204.128, which exceed the critical number by far,
resulting in well-developed convective vortices (as visible in the figures).

To examine behavior below Ra, we increased the thermal diffusivity from 0.00000237 to 0.00237, reducing Rayleigh number to 895.204,
The simulation was run until t= 10000 (sufficient time for vortex development in the baseline case) 

  <img src="images/ws2/Rayleigh_500_alphax1000.png" width="400" />
  <img src="images/ws2/Rayleigh_500_alphax1000_t.png" width="400" />
  <p><em>The velocity(left) and Temperature(right) distribution of Rayleigh-B´enard Convection when Rayleigh Number
  is under the critical value</em></p>
</div>
Simulation result reveals that no convection cells form when Ra = 895.204, which is under the critical Rayleigh value.
Also, the temperature distribution within the cavity shows a smooth, parallel isotherm, which is a characteristic of conductive heat transfer.
We then conclude that in the subcritical region, the heat transfer mechanism is dominated by the conduction, instead of convection.

[^2]https://en.wikipedia.org/wiki/Rayleigh%E2%80%93B%C3%A9nard_convection#cite_note-koschmieder-5

## Feedback Requests
Is the result of the Fluid Trap when setting beta=0.007 from the simulation valid?
Is the plot greatly describe the real action of the fluid? Or it is some unstable result because its Rayleigh Number is large
