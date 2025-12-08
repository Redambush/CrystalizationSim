# ICE DENDRITE GROWTH (WATER SOLIDIFICATION)

This example is pre-configured to simulate dendritic crystal growth of ice from undercooled water using a phase field + temperature (Stefan-type) model. The setup is suitable for comparison with experimental data on pure water solidification.

**Physical mapping and parameters:**
- Melting temperature of water: 273.15 K
- Initial liquid temperature: 260–270 K (undercooling ΔT ≈ 3–10 K)
- Thermal conductivity of water: ~0.6 W/m·K
- Thermal diffusivity: ~1.3×10⁻⁷ m²/s
- Latent heat of fusion: ~334 kJ/kg
- Density of ice: ~917 kg/m³
- All simulation parameters are dimensionless, but ratios are chosen to match these physical values. See `parameters.prm` for details and comments.

**Key simulation features:**
- Phase field (ϕ) coupled to temperature (u), with latent heat and heat diffusion.
- Sixfold anisotropy (cos(6θ)) to match hexagonal symmetry of ice dendrites.
- **3D simulation** (configured in `parameters.prm` with `Number of dimensions = 3`).
- Initial condition: small spherical solid (ice) seed at the center, surrounded by uniformly undercooled liquid.
- Boundary conditions: Dirichlet (fixed undercooling) for temperature, Neumann (zero gradient) for phase field.
- Adaptive mesh refinement for efficient 3D computation.

**Parameter file notes:**
- All key parameters are annotated in `parameters.prm`.
- Adjust `delta` for desired undercooling (e.g., delta ≈ 0.75 for ΔT ≈ 10 K).
- Anisotropy strength (`epsilonM`) and symmetry (`mult = 6.0`) are set for ice.

**Postprocessing and visualization:**
- Output files can be opened in Paraview.
- To visualize and analyze 3D dendrite growth:
  1. Use the `phi` field to visualize the solid-liquid interface (ϕ ≈ 0 isosurface).
  2. Use the "Contour" filter in Paraview to extract the ϕ = 0 isosurface for 3D visualization.
  3. Use the "Slice" filter to create 2D cross-sections through the 3D dendrite.
  4. Use the "Plot Over Line" or "Ruler" tool to measure tip radius in cross-sections.
  5. To measure tip velocity, track the tip position (maximum coordinate of the interface) over time using the "Plot Data Over Time" filter.
  6. Use volume rendering or isosurface rendering to visualize the full 3D dendritic structure.
- For more details, see Paraview documentation or the PRISMS-PF user manual.

---

# PRISMS-PF Application Formulation: dendriticSolidification

This example application implements a simple model of dendritic solidification based on the CHiMaD Benchmark Problem 3, itself based on the model given in the following article:
`Multiscale Finite-Difference-Diffusion-Monte-Carlo Method for Simulating Dendritic Solidification` by M. Plapp and A. Karma, *Journal of Computational Physics*, 165, 592-619 (2000)

This example application examines the non-isothermal solidification of a pure substance. The simulation starts with a spherical solid seed in a uniformly undercooled liquid (3D configuration). As this seed grows, two variables are tracked, an order parameter, $\phi$, that denotes whether the material is a liquid or solid and a nondimensional temperature,  $u$. The crystal structure of the solid is offset from the simulation frame for generality and to expose more readily any effects of the mesh on the dendrite shape.

## Governing Equations

Consider a free energy density given by:

$$
\begin{equation}
  \Pi = \int_{\Omega}   \left[ \frac{1}{2} W^2(\hat{n})|\nabla \phi|^2+f(\phi,u) \right]   ~dV 
\end{equation}
$$

where $\phi$ is an order parameter for the solid phase and $u$ is the dimensionaless temperature:

$$
\begin{equation}
u = \frac{T - T_m}{L/c_p}
\end{equation}
$$

for temperature $T$, melting temperature $T_m$, latent heat $L$, and specific heat $c_p$. The free energy density, $f(\phi,u)$ is given by a double-well potential:

$$
\begin{equation}
f(\phi,u) = -\frac{1}{2}\phi^2 + \frac{1}{4}\phi^4 + \lambda u \phi \left(1-\frac{2}{3} \phi^2+\frac{1}{5}\phi^4 \right)
\end{equation}
$$

where $\lambda$ is a dimensionless coupling constant. The gradient energy coefficient, $W$, is given by 

$$
\begin{equation}
W(\theta) = W_0 [1+\epsilon_m \cos[m(\theta-\theta_0)]]
\end{equation}
$$

where, $W_0$, $\epsilon_m$, and $\theta_0$ are constants and $\theta$ is the in-plane azimuthal angle, where $\tan(\theta) = \frac{\partial \phi}{\partial y} / \frac{\partial \phi}{\partial x}$.

The evolution equations are:

$$
\begin{gather}
\frac{\partial u}{\partial t} = D \nabla^2 u + \frac{1}{2}  \frac{\partial \phi}{\partial t} \\
\tau(\hat{n}) \frac{\partial \phi}{\partial t} = -\frac{\partial f}{\partial \phi} + \nabla \cdot \left[W^2(\theta) \nabla \phi \right]+  \frac{\partial}{\partial x} \left[ |\nabla \phi|^2 W(\theta) \frac{\partial W(\theta)}{\partial \left( \frac{\partial \phi}{\partial x} \right)} \right] + \frac{\partial}{\partial y} \left[ |\nabla \phi|^2 W(\theta) \frac{\partial W(\theta)}{\partial \left( \frac{\partial \phi}{\partial y} \right)} \right] 
\end{gather}
$$

where

$$
\begin{gather}
\tau(\hat{n}) = \tau_0 [1+\epsilon_m \cos[m(\theta-\theta_0)]] \\
D = \frac{0.6267 \lambda W_0^2}{\tau_0}
\end{gather}
$$

The governing equations can be written more compactly using the variable $\mu$, the driving force for the phase transformation:

$$
\begin{gather}
\frac{\partial u}{\partial t} = D \nabla^2 u + \frac{\mu}{2 \tau} \\
\tau(\hat{n}) \frac{\partial \phi}{\partial t} = \mu \\
\mu = -\frac{\partial f}{\partial \phi} + \nabla \cdot \left[W^2(\theta) \nabla \phi \right]+  \frac{\partial}{\partial x} \left[ |\nabla \phi|^2 W(\theta) \frac{\partial W(\theta)}{\partial \left( \frac{\partial \phi}{\partial x} \right)} \right] + \frac{\partial}{\partial y} \left[ |\nabla \phi|^2 W\theta) \frac{\partial W(\theta)}{\partial \left( \frac{\partial \phi}{\partial y} \right)} \right] 
\end{gather}
$$

The  $\frac{\partial W(\theta)}{\partial \left( \frac{\partial \phi}{\partial x} \right)}$ and $\frac{\partial W(\theta)}{\partial \left( \frac{\partial \phi}{\partial y} \right)}$ expressions can be evaluated using the chain rule, using $\theta$ as an intermediary (i.e. $\frac{\partial W(\theta)}{\partial \left( \frac{\partial \phi}{\partial x} \right)}=\frac{\partial W(\theta)}{\partial \theta} \frac{\partial \theta}{\partial \left( \frac{\partial \phi}{\partial x} \right)}$  and $\frac{\partial W(\theta)}{\partial \left( \frac{\partial \phi}{\partial y} \right)}=\frac{\partial W(\theta)}{\partial \theta} \frac{\partial \theta}{\partial \left( \frac{\partial \phi}{\partial y} \right)}$). Also, the last two terms can be expressed using a divergence operator, allowing them to be grouped with the second term, which will simplify matters later. Carrying out these transformations yields:

$$
\begin{align}
\mu = \left[ \phi - \lambda u \left(1 - \phi^2 \right) \right] \left(1-\phi^2\right) + \nabla \cdot \bigg[\left(W^2 \frac{\partial \phi}{\partial x} + W_0 \epsilon_m m W(\theta) \sin \left[ m \left(\theta - \theta_0 \right) \right] \frac{\partial \phi}{\partial y}\right)\hat{x}
\end{align}
$$

$$
\begin{align}
&+ \left(W^2 \frac{\partial \phi}{\partial y} -W_0 \epsilon_m m W(\theta) \sin \left[ m \left(\theta - \theta_0 \right) \right] \frac{\partial \phi}{\partial x}\right) \hat{y} \bigg]
\end{align}
$$

## Model Constants
$W_0$: Controls the interfacial thickness, default value of 1.0.

$\tau_0$: Controls the phase transformation kinetics, default value of 1.0.

$\epsilon_m$: T the strength of the anisotropy, default value of 0.05.

$D$: The thermal diffusion constant, default value of 1.0. 

$\Delta: \frac{T_m-T_0}{L/c_p}$: The level of undercooling, default value of 0.75. 

$\theta_0$: The rotation angle of the anisotropy with respect to the simulation frame, default value of 0.125 ($\sim$7.2$^\circ$).

## Time Discretization
Considering forward Euler explicit time stepping, we have the time discretized kinetics equation:

$$
\begin{gather}
u^{n+1} = u^{n} + \Delta t \left( D  \nabla^2 u^n + \frac{\mu^n}{2 \tau} \right) \\
\phi^{n+1} = \phi^n + \frac{\Delta t \mu^n}{\tau}
\end{gather}
$$

$$
\begin{align}
\mu^{n+1} =  \left[ \phi^n - \lambda u \left(1 - (\phi^n)^2 \right) \right] \left(1-(\phi^n)^2\right) + \nabla \cdot \bigg[\left(W^2 \frac{\partial \phi^n}{\partial x} + W_0 \epsilon_m m W(\theta^n) \sin \left[ m \left(\theta^n - \theta_0 \right) \right] \frac{\partial \phi^n}{\partial y}\right)\hat{x} 
\end{align}
$$

$$
\begin{align}
&+ \left(W^2 \frac{\partial \phi^n}{\partial y} -W_0 \epsilon_m m W(\theta^n) \sin \left[ m \left(\theta^n - \theta_0 \right) \right] \frac{\partial \phi^n}{\partial x}\right) \hat{y} \bigg]
\end{align}
$$

## Weak Formulation

$$
\begin{align}
\int_{\Omega}   w  u^{n+1}  ~dV = \int_{\Omega}   w \left(u^{n} + \frac{\mu^n \Delta t}{2 \tau}\right) + \nabla w \cdot (-D \Delta t \nabla u^n) ~dV 
\end{align}
$$

$$
\begin{align}
\int_{\Omega}   w  \phi^{n+1}  ~dV = \int_{\Omega}   w \left(\phi^n + \frac{\Delta t \mu^n}{\tau}\right) ~dV 
\end{align}
$$

$$
\begin{align}
r_u &= \left(u^{n} + \frac{\mu^n \Delta t}{2 \tau}\right)
\end{align}
$$

$$
\begin{align}
r_{ux} &= (-D \Delta t \nabla u^n)
\end{align}
$$

$$
\begin{align}
r_{\phi} &= \left(\phi^n + \frac{\Delta t \mu^n}{\tau}\right)
\end{align}
$$

$$
\begin{align}
\int_{\Omega}   w  \mu^{n+1}  ~dV = \int_{\Omega}   w \left[ \phi^n - \lambda u \left(1 - (\phi^n)^2 \right) \right] \left(1-(\phi^n)^2\right)
\end{align}
$$

$$
\begin{align}
&+ \nabla w \cdot \bigg[-\left(W^2 \frac{\partial \phi^n}{\partial x} + W_0 \epsilon_m m W(\theta^n) \sin \left[ m \left(\theta^n - \theta_0 \right) \right] \frac{\partial \phi^n}{\partial y}\right)\hat{x}
&- \left(W^2 \frac{\partial \phi^n}{\partial y} -W_0 \epsilon_m m W(\theta^n) \sin \left[ m \left(\theta^n - \theta_0 \right) \right] \frac{\partial \phi^n}{\partial x}\right) \hat{y} \bigg]  ~dV 
\end{align}
$$

$$
\begin{align}
r_{\mu} &= \left[ \phi^n - \lambda u \left(1 - (\phi^n)^2 \right) \right] \left(1-(\phi^n)^2\right)
\end{align}
$$

$$
\begin{align}
r_{\phi x} &= \bigg[-\left(W^2 \frac{\partial \phi^n}{\partial x} + W_0 \epsilon_m m W(\theta^n) \sin \left[ m \left(\theta^n - \theta_0 \right) \right] \frac{\partial \phi^n}{\partial y}\right)\hat{x}
&- \left(W^2 \frac{\partial \phi^n}{\partial y} -W_0 \epsilon_m m W(\theta^n) \sin \left[ m \left(\theta^n - \theta_0 \right) \right] \frac{\partial \phi^n}{\partial x}\right) \hat{y} \bigg]
\end{align}
$$


The above values of $r_{u}$, $r_{ux}$, $r_{\phi}$, and $r_{\phi x}$ and $r_{\mu}$ are used to define the residuals in the following parameters file:
`applications/dendriticSolification/parameters.h`
