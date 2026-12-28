#import "@preview/physica:0.9.8": *
#import "msdl.typ": msdl

#let ns = h(-1.5em)

#show: msdl.with(
  title: "Direct Inversion of the Lippmann-Schwinger Equation",
  authors: (
    (
      "Lyding Brumm",
      "IKP Theory Centre - TU Darmstadt",
      "lukas.brumm@tu-darmstadt.de",
    ),
  ),
  abstract: "The Lippmann-Schwinger equation was put forward in 1950 by"+
  "Lippmann and Schwinger and is an alternative form of expressing"+
  "the Schroedinger-equation to solve scattering problems more easily."+
  "The Lippmann-Schwinger equation is derived from the Schroedinger"+
  "equation and a numerical direct inversion discussed and implemented."+
  "The code is verified by computing the pp-, np, nn-scattering"+
  "for the N3LO-EM500 potential and comparing it against the NN-online"+
  "library.",
  columns: 1,
)

#heading()[Theoretical Derivation]
Starting with
$
  (E - H_0)ket(Phi) = 0
$the free Schroedinger equation
$
  G_0(t, t_0) (E - H_0) ket(Phi(t_0)) = ket(Phi(t))
$
the free Greens function can be introduced.
Likewise for, for the interacting case ($$H = H_0 + V$$) the interacting
Greens function
$
  G(t, t_0) (E - H)ket(Psi(t_0)) = ket(Psi(t))
$
can be defined. For scattering problems the initial condition is usually
taken to be in the infinite past. It is furthermore assumed that the
scattering particles are prepared in a state in which they are well
defined strictly separated wavepackets, i.e. the interaction term (while
being always present in the Hamiltonian) is of neglectable magnitude.
Effectively one obtains $ket(Phi(t_0)) = ket(Psi(t_0))$.
This allows us to write
$
  ket(Psi(t)) &= G_0(E - H_0)ket(Psi(t_0))\
  ket(Psi(t)) &= G_0(E - H_0 - V + V)ket(Psi(t_0))\
  ket(Psi(t)) &= G_0(E - H)ket(Psi(t_0)) + G_0V ket(Psi(t_0))\
  ket(Psi(t)) &= Phi(t) + G_0V ket(Psi(t_0))
$
This is the Lippmann-Schwinger equation.
With the shorthand notation $1/A := A^(-1)$ for operators
$
  ket(Psi(t)) &= Phi(t) + V/(E - H_0 plus.minus i epsilon.alt) ket(Psi(t_0))
$
is obtained, where $plus.minus i epsilon.alt$ was introduced to move the pole
which occurs if $H$ is applied to an eigenstate with energy $E$ into the complex
plain. Because $V$ is nowadays usually computed in k-space
${phi_beta = exp(i bold(k)_beta bold(r))}$ through
$chi$EFT and because $H_0$ is diagonal in that basis, it is the
canonical choice to solve the Lippmann-Schwinger equation.
With that
$
  ket(Psi_alpha^plus.minus)
    = ket(phi_beta) + integral d beta (1 / (E - H_0 plus.minus i epsilon.alt))
      ket(phi_beta) underbrace(braket(phi_beta, V, Psi_alpha^plus.minus),
      T^plus.minus_(beta alpha))\
    = ket(phi_beta) + integral d beta (1 / (E - H_0 plus.minus i epsilon.alt))
      ket(phi_beta) T^plus.minus_(beta alpha)\
    = ket(phi_beta) + integral d beta (1 / (E - E_beta plus.minus i epsilon.alt))
      ket(phi_beta) T^plus.minus_(beta alpha)
$
can be obtained, where the #strong[T-matrix] was introduced and the $H_0$ acted
on the plane-wave eigenstate in the last step. An alternative way to think about
the T-matrix is to stipulate
$
  T^plus.minus(E) ket(phi_E) = V ket(Psi^plus.minus_E)
$
that the T-matrix acts on a plane-wave like the potential act on the
interacting wavefunction, where the k-quantum number $beta$ was replaced
by the energy of the particle for a reason which will be apparent soon.
That both definitions are equivalent can be easily seen and is already
hidden in the notation $T^plus.minus_(beta alpha)$
Lets start with the ordinary definition and use the stipulated identity
$
T^plus.minus_(beta alpha)
  = braket(phi_beta, T^plus.minus, phi_alpha)
  = braket(phi_beta, V, Psi^plus.minus_alpha)
$
which already shows the statement.
The T-matrix in its own depends on the energy E of $ket(Psi^plus.minus_alpha)$.
This allows us to distinguish three separate cases for the T-matrix
and its elements $braket(phi_(E_1), T(E), phi_(E_2))$.
If $E_1 = E = E_2$ the matrix element is #strong[on-shell]
and yield scattering-observables like cross-section and phase-shifts.
If $E_1 = E != E_2$ the matrix elements are #strong[half-shell]
and through
$
braket(phi_(E_1), Psi^plus.minus_E)
  &= delta(E_1 - E) + integral d E_1 braket(phi_(E_1), phi_(E_2)) / (E - E_2 plus.minus i epsilon.alt) T^plus.minus_(E_2 E_1)\
  &= delta(E_1 - E) + T^plus.minus_(E_2 E_1) / (E - E_beta)
$
provide the full scattered wavefunction.
If all three energies are separate the matrix elements are called
#strong[off-shell] and provide the same information as the full Greens-function.
From the definition of the T-matrix and the Lippmann-Schwinger equation
for the wavefunction
$
braket(phi_beta, T^plus.minus(E), phi_alpha)
  &= braket(phi_beta, V, Psi^plus.minus_(E(p)))\
  &= braket(phi_beta, V, phi_alpha) + braket(phi_beta, 1 / (E-H_0 plus.minus i epsilon.alt), T^plus.minus_(E(p)) phi_alpha)\
  &= braket(phi_beta, V, phi_alpha) + integral (d q) / (2 pi)^3 braket(phi_beta, 1 / (E-H_0 plus.minus i epsilon.alt), phi_q) braket(phi_q, T^plus.minus_(E(p)), phi_alpha)\
$
a Lippmann-Schwinger equation for the T-matrix itself follows.
Expressed in a partial wave basis
$
braket(p' (L' S) J, T, p (L S) J) &= braket(p' (L' S) J, V, p (L S) J) \
  &+ 2/pi sum_(L'') integral_0^oo dd(q) q^2 (mel(p' (L' S) J, V, q (L'' S) J)
  mel(q (L'' S) J, T(E = p^2/m), p (L S) J)) / (p^2/m - q^2/m + i epsilon.alt)
$
is obtained.
For real interaction potentials, i.e. probability-flux conserving potentials
the integral is expected to be purely real except for the imaginary part
$i epsilon.alt$ which was added manually to tame the poles in the integrand.
This is therefor a purely mathematical artifact and no physical information
gets lost if only
$
braket(p', K(p^2), p) = braket(p', V, p) + 2 / pi integral.dash_0^oo d q q^2(V_(p' q) K_(q p)(p^2)) / (p^2 - q^2)
$
the real part of the integral is considered. Here $integral.dash$ denotes
Cauchy's principal value to handle the still divergent integrand.
A mathematical strict argument can be given through
$
lim_(epsilon.alt arrow.br 0) 1 / (x plus.minus i epsilon.alt) = \P 1/x minus.plus i pi delta(x)
$
the Sochocki-Plemelj theorem for Cauchy's principal value as a distribution.
If this is applied to the definition of the T-matrix the delta-function
only selects again the on-shell element, which is already provided
in the real part. So no information is discarded by only considering
the real part. See the addendum for a proof.

For numerical reasons (but also because $chi$EFT is a low-energy approximation)
only finite momenta up to a regularization threshold $Lambda$ must be considered.
This however does not help us with the pole in the integrand which must
handled in a different fashion. One possible way to treat integrands of the
present type is through pole subtraction.
Let
$
integral.dash_a^b d x  g(x) / (x - c)
$
be a more general form of the present integral.
The pole can be subtracted and added again
$
integral.dash_a^b d x  g(x) / (x - c)
  &= integral.dash_a^b d x  (g(x) - g(c)) / (x - c) + g(c) / (x - c)\
  &= integral.dash_a^b d x  (g(x) - g(c)) / (x - c) + g(c) integral.dash_a^b d x 1 / (x - c)\
$
which does not alter the integral at.
Through l'Hospital it can be seen, that the first integrand does not converge
anymore and therefor Cauchy's principal value coincides with the regular integral.
That is not true for the second term which however only consists of known
functions with an analytically known solution.
Putting everything together
$
integral.dash_a^b d x  g(x) / (x - c)
  &= integral_a^b d x (g(x) - g(c)) / (x - c) + g(c) ln((b - c) / (c - a))
$
is obtained, which yields
$
integral_0^Lambda d q [(q^2 V_(p'q)K_(q p) - p^2 V_(p'p)K_(p p)) / (p^2 - q^2)] + p^2 V_(p' p) K_(p p) ln((p + Lambda) / (p - Lambda)) / (2 p)
$
if applied to integral the K-matrix expression above.


#heading()[Implementational Details]
Bar

#heading()[Verification]
Bar

#heading()[Addendum]

#heading(level: 2)[Proof of the Sochocki-Plemelj theorem]
Note that
$
lim_(epsilon.alt arrow.br 0) 1 / (x plus.minus i epsilon.alt) = lim_(epsilon.alt arrow.br 0) (x / (x^2 + epsilon.alt^2) minus.plus i epsilon.alt / (x^2 + epsilon.alt^2))
$
and apply it to a suited test function to obtain
$
& lim_(epsilon.alt arrow.br 0) integral_(-oo)^oo d x ns underbrace(x^2 / (x^2 + epsilon.alt), "approaches 1 from below") ns (phi(x) - phi(-x)) / x minus.plus i integral_(-oo)^oo d x ns underbrace(epsilon.alt / (x^2 + epsilon.alt^2), "nascent delta function") ns phi(x)\
&=\P(1/x)[phi(x)] minus.plus i pi delta(x)
$
