# Group C Worksheet 3 - CFD Practical Course

## Assignment Brief

This assignment aims to apply Multiple Data parallelism concept to the previous works using the Message Passing
Interface(MPI)

## Validation
To validate the result of parallization, we try the FluidTrap case and LidDriven case. 

### **Lid-driven cavity**  with imax = 50, jmax = 50 
and (iproc, jproc) =(1, 1),(2, 2),(1, 4),(3, 2)
The simulation process speed up as the rank = iproc * jproc increase. 
For example, it takes 72.5354 seconds to run the problem setting up rank = 1 (no parallization),
and 20.7682 seconds setting up rank = 6 (iproc, jproc = 3, 2)

<div style="text-align: center;">
  <img src="images/ws3/lid_1x1.png" width="400" />
  <img src="images/ws3/lid_3x2.png" width="400" />
  <p><em>simulation result using 1(left) and 6(right) processors</em></p>
</div>

<div style="text-align: center;">
  <img src="images/ws3/lid_iter_max.png" width="400" />
  <img src="images/ws3/lid_res.png" width="400" />
  <p><em>interation numbers and residual over entire simulation period using 1 and 6 processors</em></p>
</div>

The convergence behavior shown as the overlapped plots of the paraview plot of the simulation result and residual & 
iteration number reveal that the parallization does not affect the value of simulation and its convergence behavior. 
Thus the validity of parallization is qualified.

### **FluidTrap** with (iproc, jproc) = (1, 1),(2, 3),(3, 2).
The simulation process speed up as the rank = iproc * jproc increase. 
For example, it takes 180.929 seconds to run the problem setting up rank = 1 (no parallization),
and 54.2065 seconds setting up rank = 6 (iproc, jproc = 3, 2)

<div style="text-align: center;">
  <img src="images/ws3/fluidtrap_1x1.png" width="400" />
  <img src="images/ws3/fluidtrap_3x2.png" width="400" />
  <p><em>simulation result using 1(left) and 6(right) processors</em></p>
</div>

<div style="text-align: center;">
  <img src="images/ws3/fluid_trap_iter_max.png" width="400" />
  <img src="images/ws3/fluid_trap_res.png" width="400" />
  <p><em>interation numbers and residual over entire simulation period using 1 and 6 processors</em></p>
</div>

The convergence behavior shown as the overlapped plots of the paraview plot of the simulation result and
residual & iteration number reveal that the parallization does not affect the value of simulation and its 
convergence behavior. Thus the validity of parallization is qualified.

## Performance Analysis
To measure the runtime, we ultilize  MPI_Wtime() function to better capture the run time of parallization process.
Only the steps regarding simulation process are taken into account for the time measurement.

The Speedup is defined as T(1)/T(p), where T(1) and T(p) are the run time using 1 and 9 processors, respectively.
And the parallel efficiency,defined as S(p)/p,  is a metric that quantifies how effectively a parallelized computation 
utilizes multiple processors compared to the ideal linear speedup.

### **Strong scaling Analysis** ###

The strong scaling analysis aim to measures speedup and parallel efficiency. Thus the problem size is fixed. We 
run Rayleigh-B´enard case(imax=40, jmax=18, t_end=5000) in ws2 for analyzation. 

<div style="text-align: center;">
  <img src="images/ws3/strong_analysis_parallelEfficiency.png" width="400" />
  <img src="images/ws3/speedup.png" width="400" />
  <p><em>parallel efficiency and the speed up over different number of processors</em></p>
</div>

In an ideal parallel computing scenario, speedup should scale linearly with the number of processors (S(p) = p), 
maintaining perfect parallel efficiency (E(p) = 1). However, our experimental results reveal two significant deviations 
from this theoretical expectation:

Progressive Efficiency Loss:

The parallel efficiency demonstrates a monotonic decline as processor count increases, indicating diminishing returns 
in speed improvement.

Critical Threshold:
More notably, when the processor count exceeds 12, the system exhibits an anomalous performance inversion:
Absolute speedup decreases (S(p) < S(12) for p > 12), which indicate additional processors more than 12
actually degrade the overall performance.

This can be attributed to:

1. Overhead: parallization itself cost. Adding procrssors requires additional resource. There are much more
ghost cells as more processors are augmented to the parallization process. Each ghost cell consume computational resource
because of the exchanging (or communication) process. Also, more time is required for synchronization. 

2. Limitation of Memory Bandwidth: More memory is required with increase number of processors doing their task simontaneously.
Thus, the memory bandwidth is easier to saturate, forcing the processors unultilized and decrease the performance. 

Parallelization inherently increases communication and synchronization costs (e.g., ghost cell exchanges, MPI latency)
On the other hand, memory bandwidth saturation occurs when aggregate requests exceed available bandwidth, 
forcing processors to idle. Together, we get degrade of performance as we use too many processors. 

We also do the strong scaling analysis on Lid-Driven Cavity case(imax= 60, jmax= 60, t_end=50).

<div style="text-align: center;">
  <img src="images/ws3/strong_anaysis_lid_parallelEfficiency.png" width="400" />
  <img src="images/ws3/strong_anaysis_lid_speedup.png" width="400" />
  <p><em>parallel efficiency and the speed up of Lid-Driven Cavity case over different number of processors</em></p>
</div>

The trend follows the same pattern of the Rayleigh-B´enard case. A critical threshold at around 12-15 number 
of processors can be observed. However, the degrade occurs more gradually compared to the Rayleigh-B´enard case.
We attibute this to the less workload of Lid-Driven Case compared to Rayleigh-B´enard case. The lower computational 
intensity and less complexity of Lid-Driven Case cause less pronounce overhead and memory bandwidth saturation.

### **Weak scaling Analysis** ###

The weak scaling analsis aim to measure how well the code handles bigger problems as you use more ranks.
We assign different imax and jmax parameters porportional to the number of processes, so each rank has the same workload.

We run LidDriven case(imax=20, jmax=20 for only one processor running) for weak scaling analysis. 
And adjust the (imax, jmax) porportional to the number of processors.

<div style="text-align: center;">
  <img src="images/ws3/weak_analysis_parallelEfficiency.png" width="400" />
  <img src="images/ws3/weak_speedup.png" width="400" />
  <p><em>parallel efficiency and the speed up of Lid-Driven Cavity case over different number of processors</em></p>
</div>

Ideally, speedup should maintain a value of S(p) = 1, provided that the workload per rank remains constant (by proportionally 
adjusting imax and jmax with number of processors). If we only need to consider the computation on the fluid cells, computation
tasks assigned for each rank should be at the same amount. 

However, experimental demonstrates that the speed up and the parallel efficiency decline as more processors are used. 
This may due to the additional tasks other than fluid cells calculation.
Just as we mentioned at the last section, as we add more processors, there are more ghost cells that require the value exchange(or communicate)
to other cells. Together with the synchronization costs, overhead issue occurs.

In addition, the task with increasing imax and jmax require higher memory bandwidth with augmented processors. It is easier 
to reach memory bandwidth saturation as we expand the problem size. Even we ultilize more processors, we can not expect the processors realize their 100% performance due to this bottleneck. 

These factors jointly cause speedup decay as both the processor count and problem size grow. 

### Feedback Requests

1. We use the computer with 16 core CPU, then it will raise error if we use 17 rank. Is this commonly the case? Would it
be possible to use the rank over the number of the core of CPU   

2. Is that the more heavier the task is, the easier to have overthread problem?

3. Is the degrade of our plot of speedup(the downward slope when the core exceed 12) cause by memory bandwidth
saturation, or by other effect?