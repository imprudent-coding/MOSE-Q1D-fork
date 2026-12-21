# Equations

MOSE-Q1D solves the Euler equations of a mixture of \(n_s\) ideal gases in a duct of cross-section area \(A(x)\):

$$
\frac{\partial (\rho_s A)}{\partial t} + \frac{\partial (\rho_s u A)}{\partial x} = \dot\omega_s A, \qquad s = 1,\dots,n_s
$$

$$
\frac{\partial (\rho u A)}{\partial t} + \frac{\partial \left[(\rho u^2 + p) A\right]}{\partial x} = p \frac{dA}{dx}
$$

$$
\frac{\partial (\rho E A)}{\partial t} + \frac{\partial (\rho u H A)}{\partial x} = 0
$$

with \(\rho = \sum_s \rho_s\), \(E = e + u^2/2\), \(H = E + p/\rho\) and \(p = \rho R T\), where
\(R = \sum_s Y_s R_u / W_s\). Enthalpies and specific heats depend on temperature, from the tables of the gas, and
include the formation enthalpies, so reactions release heat without a source term in the energy equation.

The quasi-1D model assumes that the quantities are uniform over each cross section and that the area varies slowly
with \(x\).
