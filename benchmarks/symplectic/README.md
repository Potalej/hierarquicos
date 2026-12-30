# Symplecticness

To test how the hierachical tree methods affect the symplecticness of the integrators based on the Symplectic Euler Method, we test the symmetry condition for the Jacobian matrix of $F$:

$$
\epsilon_F := \dfrac{|DF - D^t F|}{3N(N-1)/2}.
$$

To evaluate $DF$, we use a finite difference scheme. This is very expensive, so we considered only the $x$ cordinate:

$$
\tilde \epsilon_F := \dfrac{|D_XF - D_X^t F|}{N(N-1)/2}.
$$