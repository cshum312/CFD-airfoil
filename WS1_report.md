# Group C Worksheet 1 - CFD Practical Course

## Assignment Brief

This assignment aims to simulate a Lid Driven Cavity flow case, which is Worksheet 1 from the CFD Practical course.

## Visualizations of Base Case
To test whether our code was providing us with valid solutions that were visualizable, we utilized Paraview on the output .vtk files and produced visualizations of velocity and pressure. 

<div style="text-align: center;">
  <img src="/images/velocityMag_Base.png" width="400" />
  <img src="/images/pressure_Base.png" width="400" />
  <p><em>Velocity Magnitude and Pressure Surface Plots for Base Case</em></p>
</div>

<div style="text-align: center;">
  <img src="/images/velocityX_Base.png" width="400" /> 
  <img src="/images/velocityY_Base.png" width="400" />
  <p><em>x-Direction and y-Direction Velocity Surface Plots for Base Case</em></p>
</div>

As seen from the initial surface plots, the Lid Driven Cavity flow case is produced and simulated in the code, by the implementation of the IC and BC as well as the relevant 2D NSE. The outputs were also able to have the Glyph and Stream Tracer filters applied to better visualize the movement of the flow.

<div style="text-align: center;">
  <img src="/images/velocityMagGlyphColor_Base.png" width="400" />
  <img src="/images/velocityMagStream_Base.png" width="400" />
  <p><em>Flow Glyph and Stream Plots for Base Case</em></p>
</div>

## Effect of Relaxation ($\omega$) and Itermax on SOR
To analyze the relationship between the relaxation parameter ω and the max iteration count, 
we observe the convergence behavior when solving the 2D Poisson equation, where we use SOR and the
choice of ω is critical for efficient convergence(we regard it as converge when residual<tolerance=0.001. 
We collect the residual and the # of iteration we need for the convergence in the first timestep to ensure
we estimate the SOR solvers with different omega in the same boundary condition. 


- Relaxation Methods:
SOR method solving Pressure Poisson: 

$$
p_{i,j}^{t+1} = (1 - \omega)p_{i,j}^t + \frac{\omega}{2\left(\frac{1}{(\Delta x)^2} + \frac{1}{(\Delta y)^2}\right)}
\left[
\frac{p_{i+1,j}^t + p_{i-1,j}^{t+1}}{(\Delta x)^2} + 
\frac{p_{i,j+1}^t + p_{i,j-1}^{t+1}}{(\Delta y)^2} - 
\text{rhs}_{i,j}
\right]
$$

**Under-relaxation (0 < ω < 1)**
The new solution is blended with its previous value. The update get coefficient smaller than 1, which means it
 slow changes between iterations. This improves stability 
but reduces convergence speed.

**No relaxation (ω = 1)**
This corresponds to the standard Gauss-Seidel method.

**Over-relaxation (1 < ω < 2)**
Updates are more aggressive, accelerating convergence. However, excessive ω can cause overshooting and instability.
Over-relaxation is particularly effective for symmetric, positive-definite systems like the discretized Poisson equation.
Compared to the under-relaxation method, it update the value aggressively. It improve the 
rate of convergence though, but can make the overshooting worse if the . It especially helps for solving symmetric, 
positive definite linear system, such as discretized Poisson Equation.

typically, the best w for 2D Poisson Equation can be represented as

 $\omega_{\text{opt}} \approx \frac{2}{1 + \sin\left( \frac{\pi}{N} \right)}$

 In case in problem5 we use imax=50; jmax=50; Thus we can substitute N =50 in above equation, and get the best w approximately equals
 to 1.88.
 
- Experimental Result


 Experimental results, however, suggest a slightly higher optimal value of ω ≈ 1.96, 
 which may account for boundary effects or discretization specifics not captured by the theoretical estimate.

<div align="center">

| Omega | # of iteration we need for the convergence | 
|----------|----------|
| 0.25 | 28301 | 
| 0.5 | 12192 | 
| 0.75 | 6823 | 
| 1 | 4139 | 
| 1.25 | 2530 | 
| 1.75 | 704 | 
| 1.8| 579 | 
| 1.95| 241 | 
| 1.96| 221 | 
| 1.97| 235  | 
| 1.98| 315  | 
</div>

<p><em># of iteration necessary to reach convergence over different omega</em></p>

<div style="text-align: center;">
<img src="/images/prob5_omega_vs_number_of_iteration.png"  width="400" />
<img src="/images/res_different_omega.png" width="400" />
<p><em>Number of necessary iteration loop estimation over different omega</em></p>
</div>

From the convergence behavior shown in the figure and the table, we can draw several key conclusions:
 1. Optimal Relaxation Factor
The minimum number of iterations occurs at **ω = 1.96**, establishing this as the optimal relaxation parameter for this system configuration.
 2. Pre-Optimal Behavior
For ω < 1.96, we observe:
- Monotonic increase in required iterations as ω decreases  
- Smaller ω values result in more conservative updates  
3. Update Characteristics
At ω = 1.96: The system achieves rapid convergence through aggressive updates
For ω < 1.96: The solution evolves more smoothly but requires additional iterations
This represents the fundamental trade-off between update magnitude and convergence rate in SOR methods

## Effect of Time Step on Stability
The time step must satisfy Courant-Friedrichs-Levi (CFL) conditions to ensure the stability:  
1. **|uₘₐₓ| δt < δx**  
2. **|vₘₐₓ| δt < δy** 
3. **2νδt < (δx)²(δy)² / [(δx)² + (δy)²]**  
where:  
- `ν` = viscosity,  
- `δt` = time step,  
- `δx`, `δy` = grid spacings. 


in this case, ν=0.01, δx=δy = 1/50, substitute into 3. we can get δt < 0.01,
we assume uₘₐₓ and vₘₐₓ not greater than 1, the given velocity of the moving wall, since the gravity is set to zero.
thus from 1 and 2 we can get δt < 0.02.
We then pick up the bound δt < 0.01.

- Experimental Result

<div style="text-align: center;">
  <img src="/images/iteration_different_dt.png" width="400" />
  <img src="/images/res_different_dt.png" width="400" />
  <p><em>Stability estimation over different dt& Convergence estimation for dt=0.01 & dt=0.001</em></p>
</div>

We can see that the residual strikes to infinity if dt is larger than 0.01, which indicate the unstability of the solver.
This match the restriction we calculated from the previous section. 
Additionally, we plot # of iteration over dt = 0.01 and dt = 0.001 to make their convergence behaviour clear.

## Effect of Grid Size on Convergence
The Courant-Friedrichs-Levi (CFL) conditions need to be satisfied to ensure the stability.
From problem7 we estimate the case $\nu = 0.001$ and $dt = 0.05$ (fixed).
Plugging these variable into  **2νδt < (δx)²(δy)² / [(δx)² + (δy)²]** :
we get δx >0.01414, which ,mean imax = 1/δx should be no greater than 70.
Also we assume uₘₐₓ and vₘₐₓ not greater than 1 due to the conservation of energy, 
we plug in  uₘₐₓ = vₘₐₓ =1 into the rest of Courant-Friedrichs-Levi (CFL) condition and get the boundary
0.05 < δx, which indicate imax = 1/δx should be smaller than 20. 

- Experimental Result 

<div style="text-align: center;">
  <img src="/images/res_different_grid.png" width="400" />
  <img src="/images/iteration_different_grid.png" width="400" />
  <p><em>Stability estimation over different grid size& Convergence estimation for grid 16x16</em></p>
</div>
We can see that all the residual strikes to infinity, which indicate unstability, except from grid size 16x16 and grid size 19x19.
Start from grid size 20x20, the residual diverge within the time period less than 50.
This suggest the boundary we claimed in the last section: imax should be smaller than 20.
And the more the imax distance from boundary value imax=20, the faster the residual goes to infinity.

From the above analysis we conclude that the grid size should be smaller than 20x20. 
As the result, we conclude the failure of the solvers comes from the violation of the CFL condition.

we observe that the solver of grid size 16x16 converge, but in a unsmooth manner. 
<div style="text-align: center;">
  <img src="/images/prob_7_16x16.png" height="300" />
  <img src="images/prob_7_50x50_dt0.01.png" height="300"/>
  <p><em>Solution visualization of the grid size 16x16 and 50x50(setting dt=0.01) in left and right figure, respectively</em></p>
</div>
We compare the solution outcome of the grid size 16x16 with finer grid, 50x50(setting dt=0.01).
From the visulization we can see 16x16 would not be accurate enough to solve the problem. However,
the CFL restrict the grid size for such dt. We then conclude we should choose smaller time step to match a finer grid. 

## Effect of Kinematic Viscosity (&nu;) on Adaptive Time Stepping

In this exercise, the characteristic of &nu; was critical in the calculations, as it was a factor that played heavily into the time discretization due to its role in the momentum-diffusion portion of the NSE. It influenced the adaptive time stepping function and when calculating F and G for subsequent timesteps. By adjusting &nu; for the following values: 0.01 (Base Case), 0.002, 0.0005, 0.0001, the flow behavior was changed significantly due to the change in material property. (Other relevant Figures, such as X-Dir and Y-Dir Velocity Surface Plots, Glyph Plots, and Stream Tracer Plots are in the folder /images)

<div style="text-align: center;">
  <img src="/images/velocityMag_nu0.002.png" width="400" />
  <img src="/images/pressure_nu0.002.png" width="400" />
  <p><em>Velocity and Pressure Surface Plots for &nu; = 0.002</em></p>
</div>

<div style="text-align: center;">
  <img src="/images/velocityMag_nu0.0005.png" width="400" />
  <img src="/images/pressure_nu0.0005.png" width="400" />
  <p><em>Velocity and Pressure Surface Plots for &nu; = 0.0005</em></p>
</div>

<div style="text-align: center;">
  <img src="/images/velocityMag_nu0.0001.png" width="400" />
  <img src="/images/pressure_nu0.0001.png" width="400" />
  <p><em>Velocity and Pressure Surface Plots for &nu; = 0.0001</em></p>
</div>

Furthermore, when investigating the change in adaptive time stepping by plotting the simulated time to current timestep, the pattern shows that until &nu; = 0.0005, the timesteps get larger as &nu; decreases. However, when &nu; = 0.0001, a peculiar behavior is obtained as the flow is nearly inviscid. 

<div style="text-align: center;">
  <img src="/images/timestep_vs_time_progression_full.png" width="400" />
  <img src="/images/timestep_vs_time_progression_first1000.png" width="400" />
  <p><em>Timestep vs. Time Progression Plots</em></p>
</div>

It is observable that the simulation takes more timesteps and no longer follows the pattern where decreasing &nu; leads to larger (and lesser) timesteps. However, the pattern is followed slightly in the first 300 timesteps (with larger timesteps), then slowly adapt and the timesteps decrease in size, leading to more timesteps required to simulate the entire timeframe. 

<div style="text-align: center;">
  <img src="/images/timestep_vs_residuals_first100.png" width="400" />
  <img src="/images/timestep_vs_residuals.png" width="400" />
  <p><em>Timestep vs. Residual Plots</em></p>
</div>

When observing the final residuals for both when max iterations are reached (mostly depicted in the first 100 timesteps) and when the residual is meets the tolerance threshold, the indication that the &nu; = 0.0001 case has the most instances where the residual is higher than the tolerance. This indicates that it is potentially numerically unstable at specific timesteps, despite still being able to generate the simulated flow for the overall timeframe. It is the only case where this happens. All of the other cases of kinematic viscosity maintain residual values at every timestep that do not exceed the tolerance and reach itermax.

## Worksheet2 Report:
please see https://gitlab.lrz.de/cfd-lab/group-c-cfd-lab/-/blob/base_case_solved_ws2/WS2_report.md?ref_type=heads

## Feedback Requests
1. how can we reduce the storage in this program
2. how will we select w for the SOR solver? Is the number of iteration we needed is the only concern


## Interesting Implementations
1. We implement four sides of Moving Wall Condition. That is, our program can handle slipping lids 
   problem with rectangular cavity with any side of slippling wall. 

2. We record the residual and the iteration needed for the SOR solvers in every timestep. After
   running output, in the directory ../build/plot_data you can see res.txt saving these data.

