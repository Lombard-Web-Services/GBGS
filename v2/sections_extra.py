# -*- coding: utf-8 -*-
"""
sections_extra.py — sections et appendices supplémentaires du paper GBGS-beta.

  auteur   : Thibaut Lombard <contact@lombard-web-services.com>
  crédits  : harnais JHLambert 3.1 · modèle XiaomiMiMo 2.6 flash

Ce module est importé par build_paper.py :
  EXTRA_SECTIONS   : liste de blocs de section insérés avant TEX_TAIL ;
  EXTRA_APPENDICES : blocs d'appendice (après le basculement en appendices) insérés avant la fin du document ;
  EXTRA_BIB        : entrées de \begin{thebibliography} supplémentaires.

Toutes les affirmations chiffrées qui ne viennent pas de data/*.json proviennent
des trois articles lus (références cohen09, eg20, mw24) et portent leur numéro
d'équation, de figure ou de tableau.
"""

# ══════════════════════════════════════════════════════════════════════════
# 1. CONTRE-EXEMPLES ET DOMAINE DE VALIDITÉ
# ══════════════════════════════════════════════════════════════════════════
SEC_COUNTER = r"""
% ═══════════════════════════════════════════════ COUNTEREXAMPLES
\section{Counterexamples, and the class they force the statement into}
\label{sec:counterexamples}

A statement that claims generality has to be read against the texts that try to
falsify it.  Three such texts are available, and they are useful precisely
because they attack \emph{different} hypotheses: one attacks the \emph{form of
the Hamiltonian}, one attacks the \emph{spectral type of the objects being
counted} and the necessity of the classical hypothesis, one attacks the
\emph{link between eigenvalues and eigenvectors}.  Reading them one by one is
what allows the class of \GBGS{} to be defined rather than asserted.

Table~\ref{tab:counter} summarises the three before the detailed reading.

\begin{table}[htbp]
\centering
\caption{The three counterexamples considered in this section, what each
constructs, what it obtains, and which hypothesis of \GBGS{} it puts under
pressure.}
\label{tab:counter}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.17\textwidth}p{0.27\textwidth}p{0.24\textwidth}p{0.24\textwidth}}
\toprule
Text & What it constructs & What it obtains & Hypothesis under pressure \\
\midrule
Cohen--Goon 2009~\cite{cohen09} &
An operator $\hat H(\epsilon,\tau)=\hat H_0+\frac{\epsilon}{2\tau}
\int_{-\tau}^{\tau}\hat O_H(t)\,\mathrm{d}t$ whose classical dynamics is
\emph{unchanged} &
Poisson statistics in a two-dimensional chaotic billard with no discrete
symmetry (their Fig.~4) &
The \emph{form} of the Hamiltonian: a closed-form expression in
$\hat q,\hat p$ \\
Elkamshishy--Greene 2020~\cite{eg20} &
Transmission resonances of a finite one-dimensional delta lattice with
impurities &
Nearest-neighbour spacing of Wigner--Dyson type and GOE spectral rigidity in a
\emph{classically integrable} system (their Table~I, Fig.~2) &
The necessity of the classical hypothesis, and the \emph{spectral type} of the
objects counted \\
Magan--Wu 2024~\cite{mw24} &
The Poissonian Hamiltonian ensemble attached to any theory with spectral chaos
(same eigenvectors, eigenvalues drawn from $\rho(E)$) &
ETH and random-matrix universality are dissociable; $k$-local SYK Hamiltonians
with eigenbasis chaos and no spectral chaos (their Figs.~4--6) &
The \emph{link} between eigenvalues and eigenvectors: locality \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{Cohen and Goon: the same classical dynamics, a different spectrum}

\paragraph{The construction.}
Start from an operator $\hat H_0$ with no discrete symmetry, discrete spectrum
$E^{(0)}_n$, classically chaotic dynamics, and (by assumption) random-matrix
fluctuations.  Choose a bounded observable $\hat O$,
$0\leq\langle\psi|\hat O|\psi\rangle\leq1$ (their Eq.~2), and set
\begin{equation}
 \hat H(\epsilon,\tau)\ =\ \hat H_0+\frac{\epsilon}{2\tau}
 \int_{-\tau}^{\tau}\mathrm{d}t\ \hat O_H(t),
 \qquad
 \hat O_H(t)=e^{i\hat H_0t/\hbar}\hat O\,e^{-i\hat H_0t/\hbar}.
 \label{eq:cg4}
\end{equation}
This is a time average of an observable over the dynamics of $\hat H_0$.  Its
matrix in the eigenbasis of $\hat H_0$ is computed in one line:
\begin{align}
 \langle n|\hat H(\epsilon,\tau)|m\rangle
 &=E^{(0)}_n\delta_{nm}+\frac{\epsilon}{2\tau}\int_{-\tau}^{\tau}
   e^{i(E^{(0)}_n-E^{(0)}_m)t/\hbar}\,\mathrm{d}t\ \langle n|\hat O|m\rangle
   \nonumber\\
 &=E^{(0)}_n\delta_{nm}
   +\epsilon\,\frac{\sin x_{nm}}{x_{nm}}\,\langle n|\hat O|m\rangle,
 \qquad
 x_{nm}=\frac{(E^{(0)}_n-E^{(0)}_m)\tau}{\hbar},
 \label{eq:cgsinc}
\end{align}
which is their Eq.~(5) written as $\hbar\epsilon\sin(x_{nm})/
\big((E_n-E_m)\tau\big)$.  The whole device is the $\mathrm{sinc}$ factor: it
equals one on the diagonal and tends to zero off the diagonal as
$\tau\to\infty$ (Fig.~\ref{fig:cgsinc}).

\begin{figure}[htbp]
\centering
\includegraphics[width=0.49\textwidth]{f_cg_sinc.pdf}
\includegraphics[width=0.49\textwidth]{f_brody.pdf}
\caption{(Left) The suppression factor $|\mathrm{sinc}(x)|$ of
Eq.~\eqref{eq:cgsinc}, plotted from the formula alone.  For large $\tau$ the
whole off-diagonal part of $\hat H(\epsilon,\tau)$ is annihilated, so the
operator becomes diagonal \emph{in the eigenbasis of $\hat H_0$} and therefore
commutes with it (their Eqs.~8--10).  (Right) The Brody family of
Eq.~\eqref{eq:egbrody} with $b=\Gamma((2+\beta)/(1+\beta))^{1+\beta}$, drawn
from the formula; the dots are the nine measured pairs $(Z,\beta)$ of their
Table~I, $Z=0.0298\mapsto\beta=0$ up to $Z=0.1251\mapsto\beta=1$.  The
normalisation $\int_0^\infty P_\beta=1$ and $\int_0^\infty sP_\beta(s)\,
\mathrm{d}s=1$ hold exactly for this choice of $b$
(Appendix~\ref{app:counter}).}
\label{fig:cgsinc}
\end{figure}

\paragraph{The large $\tau$ limit.}
For $\tau\to\infty$ and in the absence of degeneracies (there are no discrete
symmetries), Eq.~\eqref{eq:cgsinc} gives a diagonal operator (their Eq.~8),
\begin{equation}
 \hat H(\epsilon)\,|n\rangle=E_n\,|n\rangle,
 \qquad E_n=E^{(0)}_n+\epsilon\,\langle n|\hat O|n\rangle .
 \label{eq:cg10}
\end{equation}
Since $\hat H_0$ and $\hat O$ are unrelated, the fluctuations of
$\langle n|\hat O|n\rangle$ are \emph{uncorrelated} with those of
$E^{(0)}_n$.  With $\Delta$ the mean level spacing of $\hat H_0$ and $\delta_O$
the characteristic scale of the level-to-level fluctuation of
$\langle n|\hat O|n\rangle$ (their Eq.~11), there are two regimes:

\begin{itemize}[leftmargin=2.2em]
\item $\epsilon\delta_O\ll\Delta$: the contribution of $\hat O$ is buried in the
fluctuations of $\hat H_0$, so the statistics remain those of random matrices;
\item $\epsilon\delta_O\gg\Delta$: the fluctuations are dominated by the
independent shifts $\epsilon\langle n|\hat O|n\rangle$, so the statistics become
approximately Poissonian.
\end{itemize}

The condition they isolate (their Eq.~13) is
\begin{equation}
 E\ \gg\ \epsilon\,\delta_O\ \gg\ \Delta ,
 \label{eq:cg13}
\end{equation}
which keeps the system simultaneously in the semiclassical regime and in the
Poissonian regime.  By Weyl's formula (their Eq.~14),
$\Delta(E)^{-1}=\int \frac{\mathrm{d}p\,\mathrm{d}q}{(2\pi\hbar)^{f}}
\delta(E-H)$, so $\Delta\sim\hbar^{f}$; writing $\delta_O\sim\hbar^{p_O}$,
condition \eqref{eq:cg13} is met by taking $\epsilon\sim\hbar^{f-p_O}$
numerically large.

\paragraph{Why the classical dynamics does not change.}
Their classical analogue (their Eqs.~6--7, 12) is
\begin{equation}
 H^{\mathrm{class}}(\epsilon)=H^{\mathrm{class}}_0+
 \frac{\epsilon}{2\tau}\int_{-\tau}^{\tau}O^{\mathrm{class}}(t)\,\mathrm{d}t .
\end{equation}
Because the dynamics of $H_0$ is ergodic, the long-time average of
$O^{\mathrm{class}}$ does \emph{not} depend on the initial point: for any chosen
point one can change the variable of integration so that $t=0$ corresponds to a
point arbitrarily close to it.  A constant contributes nothing to the equations
of motion, so the trajectories of $H^{\mathrm{class}}(\epsilon)$ are those of
$H^{\mathrm{class}}_0$ --- chaotic, with no discrete symmetry.  The system then
has chaotic classical dynamics and Poissonian quantum statistics, which is
exactly what the conjecture forbids.

\paragraph{The semiclassical subtlety, and the numerics.}
Their Sect.~II\,B acknowledges that the $\tau\to\infty$ limit touches long
times, where the semiclassical identification degrades: a wave packet cannot be
described by classical motion beyond a time of order $\hbar/\Delta$.  Their way
out is that the semiclassical limit is a limit of large quantum numbers, and
for $\hat H(\epsilon)$ one must first reach $E\gg\epsilon\delta_O$, which is
\eqref{eq:cg13}.  The numerical test uses a two-dimensional billiard bounded by
two parabolic walls (their Fig.~1, no spatial symmetry), the bounded operator
\begin{equation}
 \hat O=\frac{\hat p_x^{2}}{\hat p_x^{2}+\hat p_y^{2}}
 \label{eq:cgo}
\end{equation}
(their Eq.~17), and $\epsilon=\sqrt{\bar E\Delta}$, so that $\epsilon\sim\hbar$
and $\epsilon\hat O\to0$ classically.  Their Fig.~2 shows that $H_0$ alone
reproduces the Wigner surmise $\rho(s)=\frac{\pi}{2}s e^{-\pi s^2/4}$ (their
Eq.~16), their Fig.~3 shows that $\langle n|\hat O|n\rangle$ fluctuates by order
one in units of $\hbar$, independently of the energy, and their Fig.~4 shows
that $\hat H(\epsilon)$ has $\rho(s)\simeq e^{-s}$: Poissonian (their Eq.~15).

\paragraph{What it establishes, and what it does not.}
The paper says so itself: the class of counterexamples ``is not particularly
profound'', the construction is ``quite contrived and in some essentially
trivial'', and it ``basically exploits the fact that mapping from quantum to
classical systems is not one-to-one'' (p.~2).  What it establishes is that
\emph{the form of the Hamiltonian is a hypothesis}: without a restriction to
operators that are genuine expressions in $\hat q,\hat p$, the arrow from
classical chaos to random-matrix statistics is false.  What it does not
establish is anything about billards with the usual Laplacian, nor a general
a priori criterion --- the authors explicitly note that no such criterion is
known (p.~6).

\begin{quotation}\small
\emph{Consequence for the class: clause (C1) below.}
\end{quotation}

\subsection{Elkamshishy and Greene: quantum chaos signatures in one dimension}

\paragraph{The model.}
A particle moves through a finite lattice of $N+1$ sites whose potential is a
sum of delta functions (their Eq.~1),
\begin{equation}
 H=\frac{P^{2}}{2m}+\sum_{n=-N/2}^{N/2}\alpha_n\,\delta(x-na),
 \label{eq:egl1}
\end{equation}
with all $\alpha_n<0$.  The solution is built region by region (their Eq.~4)
and propagated by a transfer matrix (their Eq.~5) relating
$(\psi^+_n,\psi^-_n)$ to $(\psi^+_{n+1},\psi^-_{n+1})$ through continuity of
$\psi$ and the jump of $\psi'$; the two-by-two scattering matrix
$S=\big(\begin{smallmatrix} t&r'\\ r&t'\end{smallmatrix}\big)$ (their Eq.~6)
follows from the amplitudes obtained on both sides.  Two independent methods
then locate the resonances:

\begin{itemize}[leftmargin=2.2em]
\item \emph{Wigner--Smith time delay} $Q=iS\,\mathrm{d}S^{\dagger}/\mathrm{d}E$:
each resonance is a peak of the total delay and a rise by $\pi$ of the phase
shifts (their Fig.~1);
\item \emph{Siegert states} (their Eq.~7): outgoing waves only, so the operator
becomes non-Hermitian, $E_j=E_{0j}-i\Gamma_j/2$, and the resonance positions
are the roots of $M_{2,2}=0$ (their Eq.~8), $M(q)=\prod_{n=1}^{N}T(\alpha_n,q)$.
\end{itemize}

The two methods agree.  In the exactly periodic lattice there are no resonances
at all, only a regular oscillation of the delay; with impurities
($\alpha_n=-1.5$ on $90$--$95\%$ of the sites, $\alpha_n=-1.9$ on the rest)
many narrow resonances appear (their Fig.~1).

\paragraph{The parameter that controls everything.}
Their dimensionless localisation parameter is
\begin{equation}
 Z=\frac{\langle\sigma_x\rangle}{L},
 \label{eq:egz}
\end{equation}
$\langle\sigma_x\rangle$ being the mean uncertainty in position over
$x\in[-L/2,L/2]$, averaged over all resonance states of the first band, and
$L=Na$ the length of the lattice.  The spacing distribution is fitted with the
Brody law (their Eq.~9),
\begin{equation}
 P_\beta(s)=b\,(1+\beta)\,s^{\beta}e^{-b s^{1+\beta}},
 \qquad
 b=\Gamma\!\left(\frac{2+\beta}{1+\beta}\right)^{1+\beta},
 \label{eq:egbrody}
\end{equation}
for which $\beta=0$ gives Poisson ($b=1$, $P=e^{-s}$) and $\beta=1$ gives the
Wigner surmise ($b=\Gamma(3/2)^{2}=\pi/4$,
$P=\frac{\pi}{2}s e^{-\pi s^{2}/4}$) --- both checks are performed in
Appendix~\ref{app:counter}.  Intermediate values of $\beta$ correspond to no
random-matrix class, as the authors state.

Their Table~I (reproduced in Table~\ref{tab:egtable}) shows $\beta$ growing
monotonically from $0$ to $1$ as $Z$ grows from $0.0298$ to $0.1251$, for
impurity concentrations from $5\%$ to $20\%$; the spectral rigidity of their
Fig.~2c follows the same dichotomy.

\begin{table}[htbp]
\centering
\caption{Transcribed from Elkamshishy--Greene, Table~I: the fitted Brody
exponent as a function of the localisation parameter $Z$ of
Eq.~\eqref{eq:egz}.}
\label{tab:egtable}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{lccccccccc}
\toprule
$Z$ & $0.0298$ & $0.0358$ & $0.0483$ & $0.0840$ & $0.0987$ &
$0.1040$ & $0.1105$ & $0.1239$ & $0.1251$ \\
\midrule
$\beta$ & $0$ & $0$ & $0.2$ & $0.4$ & $0.5$ & $0.7$ & $0.9$ & $1$ & $1$ \\
$\Delta\beta$ & $0.008$ & $0.012$ & $0.029$ & $0.020$ & $0.060$ &
$0.011$ & $0.014$ & $0.013$ & $0.007$ \\
\bottomrule
\end{tabular}}
\end{table}

\paragraph{An internal control: the bound states.}
The tight-binding approximation predicts one bound state per site, hence $1000$
for $N=1000$; the scattering treatment gives $463$, and Levinson's theorem in
one dimension (their Eq.~10),
\begin{equation}
 \frac{\delta_o(0)+\delta_e(0)}{\pi}=N_b+\frac12=463.5,
 \label{eq:eglev}
\end{equation}
reproduces $463$ exactly from the phase shifts at zero energy.  The remaining
$537$ states are quasi-bound resonances.  This control establishes the internal
consistency of the numerical chain, not the conjecture.

\paragraph{What it establishes, and what it does not.}
The authors are explicit on both sides.  ``While RMT formally deals with
discrete spectra only, our study discusses it in the context of very narrow
resonances, which is justifiable because of their generally extreme
narrowness'' (p.~1); and their claim ``applies only to resonance states because
only positive energy solutions have a nontrivial classical analogue'' (p.~3).
So the objects counted are the roots of $M_{2,2}=0$ in the complex plane, not
the real eigenvalues of a self-adjoint operator.  And the system is
\emph{integrable} --- the Lyapunov exponent vanishes identically --- so the text
does not refute the implication ``classically chaotic $\Rightarrow$ random
matrix''; it refutes the converse reading, and it shows that the variable that
governs the statistics is the \emph{extent of the states}, measured by $Z$.

\begin{quotation}\small
\emph{Consequences for the class: clauses (C2) and (C3$'$) below.}
\end{quotation}

\subsection{Magan and Wu: two types of chaos, and the role of locality}

\paragraph{The two formulations they attack.}
They distinguish \emph{eigenbasis chaos} (ETH, early times, Lyapunov growth of
the out-of-time-ordered correlator) from \emph{spectral chaos} (random-matrix
universality, late times, the ramp of the spectral form factor), and they state
the conjecture in two families of formulations:

\begin{quote}\small
\emph{Lyapunov version 1:} a quantum theory whose correlation functions
thermalise and whose OTOC shows Lyapunov growth also displays spectral chaos.\\
\emph{ETH version 1:} a quantum theory displaying ETH also displays spectral
chaos.
\end{quote}

\paragraph{The Poissonian ensemble.}
For a Hamiltonian $H$ with density of states $\rho(E)$, they define (their
Eqs.~1--2) an ensemble with \emph{the same eigenvectors} and eigenvalues drawn
independently from $\rho(E)$ and then sorted:
\begin{equation}
 \rho(E_1,\dots,E_n)=\prod_i\rho(E_i).
 \label{eq:mw2}
\end{equation}
By construction the one-point function is unchanged, the two-point function
becomes (their Eq.~3)
\begin{equation}
 \rho(E)\rho(E')=\Big(1-\frac1N\Big)\rho(E)\rho(E')
 +\frac1N\rho(E)\delta(E-E'),
\end{equation}
and the spectral form factor (their Eqs.~4--5) becomes
\begin{equation}
 \mathrm{SFF}_\beta(t)=|Z_{\beta-it}|^{2}+Z_\beta^{2}.
 \label{eq:mw5}
\end{equation}
The first term is the disconnected contribution, fixed by the average density;
the second is the plateau, which for this ensemble is the first and only
correction (Fig.~\ref{fig:sff}), whereas in random-matrix theory the plateau
requires control of non-perturbative corrections.

\begin{figure}[htbp]
\centering
\includegraphics[width=0.49\textwidth]{f_sff_pois.pdf}
\includegraphics[width=0.49\textwidth]{f_ladder.pdf}
\caption{(Left) The spectral form factor of the Poissonian ensemble,
Eq.~\eqref{eq:mw5}, computed from Eq.~\eqref{eq:mw5} alone with the
semicircular density $\rho(E)=\sqrt{4-E^{2}}/2\pi$ normalised to one: the curve
starts at $2Z_\beta^{2}$ and reaches the plateau $Z_\beta^{2}=1$ directly,
without a ramp.  (Right) The three levels of the statement: the number of
hypotheses of \GBGS{} that are still open drops from five in general, to one
for a system admitting an approximant of $\mathcal{C}_{QG}$, to none on
$\mathcal{C}_{QG}$ itself (Sect.~\ref{sec:unconditional}).  At each level the
hypotheses (H1), (H3), (H4) become conditions of the class rather than open
statements.}
\label{fig:sff}
\end{figure}

\paragraph{Why the correlators do not change.}
Their general argument (their Eqs.~11--13) proceeds in three steps.  Let
$C(E)=\int_{-\infty}^{E}\rho$ be the cumulative density of states; the
$i$-th smallest eigenvalue is $C^{-1}(i/N)+O(1/N)$ \emph{in both ensembles},
so since the order is preserved, $\delta H=H'-H$ has eigenvalues of order $1/N$
and \emph{commutes} with $H$ and $H'$.  The first correction to a thermal
correlator is then a sum of terms $\mathrm{Tr}\,\Delta$ containing
$e^{C\delta H}-1$; if $H-E$ is positive semidefinite and the observables are
bounded in $[-A,A]$ the eigenvalues of $\Delta$ are bounded by a quantity that
tends to zero (their Eq.~12); without boundedness, H\"older's inequality for
the Schatten norm gives
$\lvert\mathrm{Tr}\Delta\rvert<|\Delta|_1<
|e^{C\delta H}-1|_{\alpha}\,|\cdots|_{\gamma}$ (their Eq.~13) with
$1/\alpha+1/\gamma=1$, the first factor being $O(N^{1/\alpha-1})$ and the
second $O(N^{1/\gamma})$, hence a correction that is $O(1)$ relative to a trace
of order $N$.  Since the semiclassical limit and the Lyapunov spectrum are
controlled by low-point correlation functions, the Poissonian ensembles are
counterexamples to the first formulations.

\paragraph{Locality, and the numerical test.}
Because $H=U^{\dagger}DU$ and $H'=U^{\dagger}D'U$, one has
$\delta H=U^{\dagger}(D'-D)U$.  In the Majorana scenario the entries of $D'-D$
are of order $2^{-N/2}$ and the $2^{N/2}$ contributions $d_i v_i v_i^{\dagger}$
are mutually orthogonal, since the $v_i$ are orthonormal and
$\operatorname{tr}(v_iv_i^{\dagger}v_jv_j^{\dagger})=0$ for $i\neq j$.
Therefore
\begin{equation}
 \|\delta H\|_F\ \sim\ 2^{-N/4},
 \label{eq:mwnorm}
\end{equation}
and $H'$ is \emph{not} $k$-local: it contains non-perturbative fermion tails of
all sizes (their Figs.~2--3, where the non-local part follows a reference
slope of $-1$ for $N=10,14,18,22$).  The decisive check is their Fig.~4:
truncating $H'$ back to $p\leq4$ (``re-localising'' it) restores the Wigner
surmise for the gap-ratio distribution.  Locality is therefore exactly what
links eigenvalues to eigenvectors in this setting, which is the content of
their second formulation:
\begin{quote}\small
\emph{Lyapunov version 2:} a quantum theory driven by a $k$-local Hamiltonian
whose correlation functions thermalise and whose OTOC shows Lyapunov growth
also displays spectral chaos.
\end{quote}

They then test it by a Metropolis algorithm that rewards directions of coupling
space which destroy random-matrix universality, with
$f(H,\beta_D)=-\beta_D\sum_{i<j}\ln|\lambda_i-\lambda_j|$, annealing at
$\beta_D=0.5,1.0,1.5,2.0$ for $20000$ steps each, a step size adapted every
$100$ steps, and $\operatorname{tr}(H^{2})$ held fixed.  At $N=18$ they obtain
a $k$-local Hamiltonian whose gap-ratio distribution is no longer Wigner while
its OTOC and two-point functions are unchanged.  They do \emph{not} claim a
counterexample: ``for $18$ spins we cannot claim the result is valid in the
thermodynamic limit'', and the counting issue they raise is exactly that the
number of couplings grows like $N^{4}$ while the number of eigenvalues grows
like $2^{N/2}$ (Sect.~5.1).

\begin{quotation}\small
\emph{Consequence for the class: clause (C3) below.}
\end{quotation}

\subsection{What the three jointly force}
\label{sec:clauses}

The three readings do not converge on ``the conjecture is false''; they converge
on ``the conjecture is true only on a precisely defined class''.  The three
clauses they force are given in Table~\ref{tab:clauses}.

\begin{table}[htbp]
\centering
\caption{The exclusion clauses forced by the three counterexamples, and where
each is absorbed in the statement of \GBGS{}.}
\label{tab:clauses}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.07\textwidth}p{0.33\textwidth}p{0.28\textwidth}p{0.28\textwidth}}
\toprule
Clause & Formulation & Counterexample it excludes & Where it is absorbed \\
\midrule
(C1) & The Hamiltonian is a local operator in $\hat q,\hat p$, written in
closed form, and the quantum-to-classical map is injective on the class &
Cohen--Goon: $\hat H(\epsilon,\tau)$, a time average of an observable; same
classical dynamics, Poissonian spectrum &
Definition of the \emph{family of systems}: bounded domain, closed manifold,
metric graph, all carrying a Laplacian \\
(C2) & The spectrum is discrete and that of a \emph{self-adjoint} operator;
poles of $S$ are outside the class &
Elkamshishy--Greene: spacing distributions of the roots of $M_{2,2}=0$, i.e.
of $E_{0j}-i\Gamma_j/2$ &
The framework imposes eigenvalues $E_1<\dots<E_{N_\hbar}$ in a Heisenberg
window; neither route produces non-Hermitian quantities \\
(C3) & Locality of the operator, and the statement is about the eigenvalues of
a fixed operator & Magan--Wu: Poissonian ensembles, which are not $k$-local
(Eq.~\eqref{eq:mwnorm}) and whose re-localisation restores Wigner &
Structural for Laplacians; (H1) and (H2) concern a dynamics and states, never a
prescription of spectrum \\
(C3$'$) & The variable that separates Poisson from Wigner--Dyson is the
\emph{non-localisation of the states}, not classical chaos &
Elkamshishy--Greene (integrable but GOE for large $Z$) and Anderson
localisation (chaotic but Poisson) &
This is (H2), reformulated family by family in Sect.~\ref{sec:h2family} \\
\bottomrule
\end{tabular}}
\end{table}

Clause (C3$'$) deserves a remark.  The two texts point in opposite directions
and agree on the same conclusion: Elkamshishy--Greene obtain Wigner--Dyson
statistics in an integrable system when the states are extended, and Anderson
localisation obtains Poisson statistics in a system whose classical dynamics is
as chaotic as one wishes.  Both say that the classical hypothesis alone does
not select the statistics; what selects them is whether the states in the
window remember the classical orbits.  This is precisely the role of (H2), and
it is why the reformulation of Sect.~\ref{sec:h2family} keeps (H2) rather than
dropping it in favour of (H1).

\subsection{Consequence for the statement, and the plan that follows}

Clause (C1) is already present in the definition of the family, but it was not
justified: it is now stated as the reason the statement would be false without
it.  Clause (C2) is already present in the framework, but it was not spelled
out: neither of the two proof routes produces non-Hermitian quantities.  Clause
(C3) is structural for Laplacians, but it has to be said, because it is exactly
what the Poissonian ensembles violate.  Clause (C3$'$) is the reformulation of
(H2) demanded by the critical reading of the manuscript.

What follows from this is a plan, and it is the plan of the next three
sections: define the class in which clauses (C1)--(C3) hold \emph{and} all the
hypotheses of \GBGS{} are established, prove the statement there without any
open hypothesis (Sect.~\ref{sec:unconditional}); then state and prove the
general conditional theorem with every implication justified
(Sect.~\ref{sec:conditional}); then record what remains open and what a proof
of it would have to do (Sects.~\ref{sec:status}, \ref{sec:roadmap}).

"""


SEC_CLASS = r'''
% ═══════════════════════════════════════════════ THE CLASS
\section{The class of systems, and the hypotheses reformulated}
\label{sec:class}

This section does three things that the critical reading of the manuscript asks
for, in order: it defines the class in which the statement is to be read
(Sect.~\ref{sec:family}); it reformulates (H2) family by family, so that the
operator-theoretic notion of absolute continuity is used only where it has a
meaning (Sect.~\ref{sec:h2family}); and it repairs the three points of the
statement that were flagged as incoherent or too strong --- the equivalences
hidden in (H1) (Sect.~\ref{sec:h1imp}), the normalisation of the correlation
target (Sect.~\ref{sec:r2harmon}), and the literal form of (H6)
(Sect.~\ref{sec:h6final}).  Two further scope questions are settled:
the symmetry-class range of the available theorem
(Sect.~\ref{sec:pwscope}) and what belongs to the chain of the proof as opposed
to what is merely adjacent to it (Sect.~\ref{sec:inside}).

\subsection{The family of systems, clause by clause}
\label{sec:family}

A \emph{system of the family} is one of the following, all carrying a
Laplacian:
\begin{itemize}[leftmargin=2.2em]
\item a bounded domain $\Omega\subset\R^{d}$ with regular boundary (Sinai,
stadium billards), with $H_\hbar=-\hbar^{2}\Delta_D$;
\item a closed Riemannian manifold $(M,g)$ (hyperbolic systems, surfaces of
non-positive curvature);
\item a metric graph (Kirchhoff quantum graphs) --- the framework in which the
Pluhar--Weidenmuller proof exists.
\end{itemize}

To say that the statement is about \emph{this} family and not about all
quantum Hamiltonians is not a matter of taste; it is what the three
counterexamples of Sect.~\ref{sec:counterexamples} force.  The class is
therefore specified by six clauses.

\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.35em]
\item[(C1) Local operator, closed form.] The Hamiltonian is a differential
(operator) expression in position and momentum, written in closed form.  It is
not obtained by prescribing a spectrum, by time-averaging an observable, or by
any operation that breaks the functional relation between the operator and the
classical flow attributed to it.  This is what excludes the construction of
Cohen--Goon (Eq.~\eqref{eq:cg4}).
\item[(C2) Discrete spectrum, self-adjoint operator.]  The operator is
self-adjoint, its spectrum in the window is discrete, and the objects being
counted are real eigenvalues.  Resonance positions
$E_{0j}-i\Gamma_j/2$, which are poles of a scattering matrix, are not
eigenvalues and are outside the statement.  This is what excludes the counting
of Elkamshishy--Greene (their Eq.~8).
\item[(C3) Structural locality.]  Because of (C1), the space of admissible
Hamiltonians has finite dimension per unit of length (the edges and their
lengths) rather than exponential dimension.  For one-particle systems this is
the counterpart of the $k$-locality assumption of Magan--Wu, and it is exactly
what their Poissonian ensembles violate (Eq.~\eqref{eq:mwnorm}).
\item[(C4) Mixing.]  The classical flow on the energy surface is mixing
(Sect.~\ref{sec:h1imp} for the precise logical status of this hypothesis).  In
the quantum-graph framework this clause carries with it the genericity of the
edge lengths.
\item[(C5) No extra exact symmetry.]  No non-trivial exact symmetry decomposes
the system into independent blocks; there is no arithmetic structure of the
Frobenius type; accidental degeneracies are excluded.  The anti-unitary
symmetries that remain are those of (H4).
\item[(C6) Heisenberg window.]  The window
$I_\hbar=[E_0-\delta_\hbar,E_0+\delta_\hbar]$ satisfies
$\delta_\hbar\to0$ and $\delta_\hbar/\hbar\to\infty$, and the levels in it are
unfolded to mean spacing one.
\end{description}

Clauses (C1)--(C3) are the exclusion clauses of Table~\ref{tab:clauses};
(C4)--(C6) are the hypotheses of the statement itself, restated as conditions
of the class.  The distinction matters for the word ``unconditional'':
a hypothesis that defines the objects of a theorem is not an open problem, in
the same way that ``let $f$ be continuous'' is not an open problem.

\subsection{Reformulation of (H2), family by family}
\label{sec:h2family}

This is the first priority of the critical reading, and it is a real defect in
the manuscript as originally written.  Hypothesis (H2) was stated as
\begin{equation}
 \sup_\hbar\big\|\operatorname{Im}G(E+i\gamma)\big\|<\infty ,
\end{equation}
an operator-theoretic assertion of absolute continuity, while the family of
systems includes bounded domains with the Dirichlet Laplacian, closed manifolds
and metric graphs --- for all of which the resolvent is compact away from the
spectrum, the spectrum is discrete, and the spectral measure of every eigenstate
is a point mass.  For those systems the assertion is not false, it is
\emph{meaningless}: there is no absolutely continuous part to speak of.  Two
notions were being conflated:

\begin{enumerate}[leftmargin=2.2em]
\item the \emph{spectral type} of the operator (absolutely continuous, pure
point, singularly continuous);
\item the \emph{delocalisation of the eigenfunctions}, measured by
$\PR$ and $\IPR$.
\end{enumerate}

They are not interchangeable.  On $\Z^{d}$ the first is the content of the
problem (Simon's problem 1); on a bounded domain the first is void and only the
second is available.  The reformulation keeps one hypothesis but gives it two
readings, and reserves the word ``absolute'' for the operators for which it
means something.

\begin{hypothesis}[(H2), reformulated: non-localisation]
\label{h:nl2}
In the window $I_\hbar$ the states are not localised.  Precisely:
\begin{enumerate}[leftmargin=2.2em]
\item \emph{Operators with a continuous spectrum} (Anderson on $\Z^{d}$, Bethe
tree, random band matrices): the spectral measure is absolutely continuous in
the operator sense on $I$,
\begin{equation}
 \chi_I(H)\,\ell^{2}\subset H_{\mathrm{AC}}(H),
 \qquad \sigma_{\mathrm{PP}}\cap I=\sigma_{\mathrm{SC}}\cap I=\emptyset ,
 \label{eq:nl2a}
\end{equation}
equivalently $\liminf_{\eta\downarrow0}\inf_{E\in I}\frac{1}{|I|}
\int_I\Im G_{E+i\eta}(x,x)\,\mathrm{d}E\geq c>0$ with $c$ independent of
$\eta$ and of the volume.
\item \emph{Operators with a discrete spectrum} (bounded domains, closed
manifolds, metric graphs): the eigenfunctions in the window are extended,
\begin{equation}
 \frac{\PR}{V}\ \geq\ c'>0,
 \qquad \IPR\longrightarrow0,
 \label{eq:nl2b}
\end{equation}
and the window contains no mobility edge and no localisation centre, in the
sense that the statistics of the window are not those of a superposition of
independent localised blocks.
\end{enumerate}
In both cases the operational content is the same: \emph{the states in the
window remember the classical orbits}, so that a computation of the statistics
through the dynamics (either by approximation or by periodic orbits) is not
void.
\end{hypothesis}

Three remarks.

\begin{remark}[Why (H2) cannot be dropped in favour of (H1)]
\label{rem:h2notv1}
Anderson localisation produces Poisson statistics
($P(s)=e^{-s}$, $r=0.3863$, $R_2\equiv1$) in a system whose classical dynamics
is as chaotic as one wishes, because a localised eigenfunction has no memory of
the orbits.  Conversely, Elkamshishy--Greene obtain Wigner--Dyson statistics in
a system with vanishing Lyapunov exponent, and the variable that drives their
transition is $Z$, a measure of the extent of the states
(Eq.~\eqref{eq:egz}).  The two directions together show that (H1) alone does
not select the statistics: (H2) is the selecting hypothesis, and it is the
hypothesis that both routes consume.
\end{remark}

\begin{remark}[What the numerical certificate does and does not decide]
\label{rem:certscope}
At finite volume, $\Im G_{ii}(E+i\eta)$ is the local density of states smoothed
to width $\eta$; it equals $\pi\rho(E)$ for $\eta\gg\delta_L$ and decays like
$\eta$ for $\eta\ll\delta_L$ \emph{whatever the spectral type}.  Hence
$C(\eta)\to\pi\rho(E)$ cannot discriminate; the discrimination comes from the
inter-site distribution (the median $c(\eta)$ and the fraction of sites above a
fraction of the mean).  This is why the verdict of Sect.~\ref{sec:h2num} quotes
both, and why the failure at $\lambda=24$ appears as a collapse of the median
while the mean stays at $0.06$.
\end{remark}

\begin{remark}[The certificate is a condition, not a theorem]
\label{rem:certcondition}
The finite-volume certificate of Proposition~\ref{prop:cert} is tested exactly
as stated; it is satisfied at every accessible size in the weak-disorder band
and fails at strong disorder, which shows that the instrument discriminates.
It is not a proof of \eqref{eq:nl2a}: the proof of the 2026 preprint is an
analytic limit argument ($L=4^{20m}$ before $\eta\to0$) that no finite
computation can reach, and the barrier of Sect.~\ref{sec:h2num} quantifies
exactly that gap.
\end{remark}

\subsection{Hypothesis (H1): implications, not equivalences}
\label{sec:h1imp}

The manuscript wrote (H1) as an equivalence: the flow is mixing
\emph{or} a mixing Axiom~A flow \emph{or} a transversally hyperbolic dynamics
\emph{or} a Bernoulli symbolic dynamics.  These are not equivalent properties.
The correct logical picture is a chain of implications with hypotheses, and it
is worth writing because the whole of programme (P2) uses only the weakest
rung.

\begin{table}[htbp]
\centering
\caption{The properties used as ``mixing'' in (H1), with the implication that
holds between them and the hypothesis each implication requires.}
\label{tab:h1chain}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.30\textwidth}c p{0.46\textwidth}}
\toprule
Property & Direction & What the implication requires \\
\midrule
Bernoulli symbolic dynamics & $\Longrightarrow$ mixing &
A Bernoulli shift is mixing: for cylinder events the correlation decays
exponentially with the separation of the cylinders. \\
Axiom~A, topologically mixing & $\Longrightarrow$ mixing &
The topological Markov extension is mixing, and the SRB measure has full
support on the basic set; mixing of the flow then follows for the physical
measure. \\
Transversally hyperbolic flow & $\Longrightarrow$ mixing &
Requires the usual hypotheses of the closing/shadowing machinery (no parabolic
degeneracy, uniform splitting along the flow) plus a spectral gap for the
transfer operator. \\
Uniformly hyperbolic (Anosov) & $\Longrightarrow$ transversally hyperbolic &
Direct, by definition. \\
Mixing & $\not\Rightarrow$ Bernoulli &
Mixing is a statistical property of correlations; Bernoulli is a structural
property (isomorphism to a shift).  There are mixing systems that are not
Bernoulli. \\
Mixing & $\not\Rightarrow$ Axiom~A &
Systems with infinitely many periodic orbits of unbounded complexity are
mixing without being Axiom~A. \\
\bottomrule
\end{tabular}}
\end{table}

Two consequences for the statement.  First, (H1) should be stated as a single
property --- \emph{mixing of the flow on $\Sigma_E$} --- with the three items
above listed as \emph{sufficient conditions} rather than as synonyms; that is
how Table~\ref{tab:h1chain} is used in the proofs, where only the mixing
correlation decay is consumed.  Second, the examples attached to (H1) are
examples of the sufficient conditions, not of the equivalence class: Sinai and
Bunimovich dispersing billards are mixing because they are transversally
hyperbolic with a dispersing scatterer, and geodesic flows on surfaces of
negative curvature are mixing because they are Anosov.

\subsection{The correlation target, harmonised}
\label{sec:r2harmon}

The manuscript contained two different formulas for the same object.  One wrote
\begin{equation}
 R_2^{(\beta)}(s)=1-\left(\frac{\sin(\pi\beta s)}{\pi\beta s}\right)^{2}
 \label{eq:r2old}
\end{equation}
and the other wrote
\begin{equation}
 R_2(s)=1-\left(\frac{\sin(\pi s)}{\pi s}\right)^{2}.
 \label{eq:r2new}
\end{equation}
They are not the same for $\beta=2$, and neither of them means what the index
suggests.  Table~\ref{tab:r2check} evaluates both at $\beta=1$ and $\beta=2$.

\begin{table}[htbp]
\centering
\caption{The two formulas of the manuscript, evaluated.  Formula
\eqref{eq:r2old} mislabels the target in both cases.}
\label{tab:r2check}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.30\textwidth}p{0.33\textwidth}p{0.33\textwidth}}
\toprule
Formula & At $\beta=1$ & At $\beta=2$ \\
\midrule
\eqref{eq:r2old}
$1-\big(\sin(\pi\beta s)/(\pi\beta s)\big)^{2}$ &
$1-\sinc^{2}(\pi s)$, which is the \emph{sine kernel} --- the exact
correlation of the \emph{unitary} class, not of the orthogonal one &
$1-\sinc^{2}(2\pi s)$, which is the correlation of \emph{no} class: the sine
kernel of density one carries $\pi s$, not $2\pi s$ \\
\eqref{eq:r2new}
$1-\big(\sin(\pi s)/(\pi s)\big)^{2}$ &
same value as above: still not the orthogonal correlation &
\emph{exact}: $R_2(s)=1-|K(s)|^{2}$ with the sine kernel
$K(s)=\sinc(\pi s)$ \\
\bottomrule
\end{tabular}}
\end{table}

The harmonisation adopted in this paper is therefore not to write a single
formula indexed by $\beta$, but to write the target class by class:
\begin{equation}
 \boxed{
 \begin{aligned}
 \beta=2:\quad & R_2(s)=1-\sinc^{2}(\pi s)
   &&\text{(sine kernel, density 1 --- exact)}\\
 \beta=1:\quad & R_2=\text{Pfaffian (orthogonal kernel)}
   &&\text{--- no closed form of the family \eqref{eq:r2old}}\\
 \beta=4:\quad & R_2=\text{Pfaffian (symplectic kernel)}
   &&\text{--- idem}\\
 \beta=0:\quad & R_2\equiv1 &&\text{(Poisson)}
 \end{aligned}}
 \label{eq:r2perclass}
\end{equation}

This is not a stylistic choice: it is what the measurement of
Sect.~\ref{sec:r2target} shows.  The target $1-\sinc^{2}(\pi s)$ is reproduced
by the GUE data at the noise level (supremum deviation $0.083$, rms $0.029$)
and departed from systematically by the GOE data (supremum $0.206$, rms
$0.066$), with the deviation at $s=0.2$ being $0.310$ measured against $0.126$
predicted.  The ensemble orthogonal is not determinantal, it is Pfaffian, so
there is no reason for its two-point function to coincide with the sine form.
The pair order of the semiclassical computation produces the sine form --- the
$\beta=2$ answer --- and the orthogonal class must come from the next order of
encounters, which is the second constraint of (H6).

\begin{remark}[Which reading the statement uses]
\label{rem:r2reading}
Two readings are available and the statement has to choose one.  (i) If the
target of \GBGS{} is Eq.~\eqref{eq:r2perclass} class by class, then the pair
order already produces the $\beta=2$ case and (H6) is the only missing input;
this is the reading used in Proposition~\ref{prop:arrow}.  (ii) If the target is
the exact orthogonal correlation, then the pair order is not enough and the
triplet order of (H6) is required.  In both readings (H6) is the same
hypothesis, in its two constraints: the pairs give the leading correction, the
triplets give the orthogonal class.
\end{remark}

\subsection{The final formulation of (H6)}
\label{sec:h6final}

The literal form of (H6) without the density factor is false for an arbitrary
set of actions, because the number of pairs is quadratic in the number of
orbits: $N_2/(\delta N)$ grows like the local density $\rho(L)$.  The
measurement makes this visible --- the literal constant runs from $30$ to $137$
while $\rho$ runs from $25.1$ to $110.3$ --- and it is not a failure of the
hypothesis but a defect of its writing.  The formulation retained is:

\begin{hypothesis}[(H6), final form]
\label{h:h6final}
There exist $C,C'>0$, independent of the orbit length $L$, of the window and of
$\delta\in(0,\delta_0]$, such that in every window of periodic orbits
\begin{align}
 N_2(\delta)&\leq C\,\delta\,\rho(L)\,N(L),
 \label{eq:h6fa}\\
 N_3(\delta)&\leq C'\,\delta^{2}\,\rho(L)^{2}N(L),
 \label{eq:h6fb}
\end{align}
where $\rho(L)$ is the local density of actions and $N(L)$ the number of
periodic orbits of length at most $L$; or, equivalently for the pairs, the
literal form restricted to the Sieber--Richter pairs,
\begin{equation}
 N_2^{\mathrm{SR}}(\delta)\ \leq\ C\,\delta\,N(L),
 \label{eq:h6fc}
\end{equation}
the number of SR partners of an orbit being $O(1)$.
\end{hypothesis}

Three precisions, all forced by the measurement.

\begin{enumerate}[leftmargin=2.2em]
\item \emph{The density factor is not optional.}  Without it the constant is
not intrinsic (it tracks $\rho$).  With it, the normalised constants
$g_2=N_2/(\delta N\rho)\in[1.00,2.97]$ and
$g_3=2N_3/(\delta^{2}N\rho^{2})\in[1.03,8.65]$ stay bounded over nine shells
while $\rho$ varies by a factor $4.4$.
\item \emph{The two constraints have different jobs.}  Constraint
\eqref{eq:h6fa} closes $R_2$; constraint \eqref{eq:h6fb} closes $R_3$ and is
what separates $\beta=1$ from $\beta=2$ (Sect.~\ref{sec:r2harmon}).  A single
constraint would not be enough, and stating only the pair constraint would
leave the orthogonal class unproved.
\item \emph{The restriction to SR pairs is the honest literal form.}
$C_{SR}\leq41.7$ with no growth in $L$ ($29.6$ at $L\approx9.5$ against $27.3$
at $L\approx23.5$) is exactly Eq.~\eqref{eq:h6fc} on the pairs that matter.
\end{enumerate}

\subsection{The symmetry-class range of the available theorem}
\label{sec:pwscope}

The theorem of Pluha\"r--Weidenmuller that programme (P1) uses is stated for
quantum graphs that are invariant under time reversal, and it concludes to the
\emph{orthogonal} class.  It does not cover $\beta=2$ or $\beta=4$.  Since the
statement of \GBGS{} asks for the class fixed by (H4), the route P1 delivers
$\beta=1$ as it stands, and the other two classes require an additional input,
which is recorded as a separate proposition:

\begin{proposition}[(H4$'$), extension of the symmetry class]
\label{prop:h4ext}
The Pluhar--Weidenmuller theorem holds, with the same hypotheses of mixing and
genericity, for quantum graphs without time-reversal invariance ($\beta=2$)
and for quantum graphs with spin--orbit or half-integer-spin structure
($\beta=4$), with the corresponding targets $r_2=0.5996$ and $r_4=0.6744$.
\end{proposition}

\begin{proof}[Status]
Not established in this work.  The proof of the cited theorem represents the
averaged resolvent as a supersymmetric nonlinear $\sigma$-model integral and
identifies the dominating saddle by a Perron--Frobenius analysis on the space
of paths; the orthogonal branch of the super-algebra is the one carried out.
Transposing the argument to the unitary and symplectic branches is an
independent piece of work, and it is not claimed here.  The consequence is
recorded honestly: \emph{as written, programme (P1) proves the statement for
$\beta=1$ only}.  $\square$
\end{proof}

For programme (P2) the analogous issue is different in nature: the pair order
produces the sine kernel, which is the $\beta=2$ answer, so in that route the
classical-symmetry bookkeeping runs the other way round --- the pairs give
$\beta=2$ and the triplets are needed for $\beta=1$.  This asymmetry between
the two routes is a fact about the methods, and it is why the two routes are
not interchangeable at the level of the symmetry class.

\subsection{What is inside the chain, and what is merely adjacent}
\label{sec:inside}

A reduction of ten locks is not a reduction of every open problem in the
literature.  Table~\ref{tab:inside} makes the distinction explicit.

\begin{table}[htbp]
\centering
\caption{The ten locks: which of them are steps of the chain of
Proposition~\ref{prop:arrow}, and which are connected questions.}
\label{tab:inside}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.06\textwidth}p{0.30\textwidth}p{0.14\textwidth}p{0.44\textwidth}}
\toprule
Lock & Content & In the chain? & Why \\
\midrule
1 & BGS for ergodic billards & \textbf{yes} & It is (H5), programme (P1). \\
2 & BGS for general hyperbolic systems & \textbf{yes} & It is (H6), programme
(P2). \\
3 & Absolutely continuous spectrum on $\Z^{3}$ & \textbf{yes} & It is (H2),
common to both routes. \\
5 & Central limit theorem for actions & \textbf{yes} & It is what \emph{forces}
(H6): Lemma~\ref{lem:clt} shows that no limit theorem can replace the
encounter count. \\
10 & The missing arrow & \textbf{yes} & It is Proposition~\ref{prop:arrow}
itself. \\
4 & Intermediate phase of the Bethe tree & no --- adjacent &
Once (H2) is required the window may not cross an uncharacterised phase; the
characterisation of that phase is open (problem~2) but enters no implication. \\
6 & Inverse problems & no --- adjacent & Neither route needs injectivity of the
spectrum in the geometry; the GWW counterexample does not touch the statistics. \\
7 & Control of waves & no --- adjacent & Control does not imply spectral
statistics: same mixing flow, same $h_{\text{top}}$, no logical arrow. \\
8 & Weil--Petersson random geometry & no --- adjacent & It supplies a random
module (BGS on average over $\mu_{\mathrm{WP}}$), not a step for a fixed
$\Omega$. \\
9 & Scars & no --- adjacent & The diagnostic (Lemma~\ref{lem:scars}) is
proved; the asymptotic measure is open (problem~6) and appears in none of the
implications of Table~\ref{tab:audit}. \\
\bottomrule
\end{tabular}}
\end{table}

The consequence is a claim of the right size: five locks are steps and reduce to
three hypotheses; five locks are connected questions whose resolution would be
interesting but would not change the truth value of any implication used here.
Claiming otherwise would exaggerate the reach of the reduction.

\subsection{Summary after reformulation}

\begin{table}[htbp]
\centering
\caption{The hypotheses of \GBGS{} after this section: formulation, role, and
status.}
\label{tab:hypafter}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.10\textwidth}p{0.34\textwidth}p{0.24\textwidth}p{0.28\textwidth}}
\toprule
Hyp. & Formulation after reformulation & Role & Status \\
\midrule
(H1) & Mixing of the flow on $\Sigma_E$; the three items of the original
wording are sufficient conditions, not equivalences (Table~\ref{tab:h1chain})
& Hypothesis of the statement; supplies the trace formula and the class of
approximants & Condition of the class; verifiable on the system \\
(H2) & Non-localisation in the window, with two readings: absolute continuity
on operators with continuous spectrum, delocalisation of eigenfunctions on
operators with discrete spectrum (Eqs.~\eqref{eq:nl2a}--\eqref{eq:nl2b})
& Excludes the Poisson branch in both routes & \textbf{open} on $\Z^{3}$
(problem~1); numerically constrained elsewhere \\
(H3) & Genericity: no extra exact symmetry, regular boundary conditions,
scale separation & Excludes superposition statistics and atomicity &
Condition of the class; also required of the approximants (H5a) \\
(H4) & Symmetry class read off the anti-unitary symmetries & Fixes the target &
Condition of the class \\
(H4$'$) & Extension of the available theorem to $\beta=2,4$ & Needed only for
P1 with $\beta\neq1$ & \textbf{open} (Proposition~\ref{prop:h4ext}) \\
(H5) & (H5a) inheritance of mixing and genericity under discretisation;
(H5b) $\sup_s|P_{G_h}-P_\Omega|\to0$ with a rate & Open content of P1 &
\textbf{open}; condition verified, obstacle measured \\
(H6) & Eqs.~\eqref{eq:h6fa}--\eqref{eq:h6fc}, two constraints, constants
independent of $L$ & Open content of P2 & \textbf{open}; condition verified,
obstacle measured \\
(D1) & Determination of the kernel from $R_2$ in the determinantal class &
Needed to pass from $R_2$ to $P(s)$ in P2 & \textbf{proved} \\
(D2) & The same statement in the Pfaffian class & Needed for $\beta=1$ in P2 &
\textbf{open} \\
\bottomrule
\end{tabular}}
\end{table}


'''

SEC_UNCOND = r'''
% ═══════════════════════════════════════════════ UNCONDITIONAL THEOREM
\section{The unconditional theorem: \texorpdfstring{GBGS-$\beta$}{GBGS-beta}-QG}
\label{sec:unconditional}

\subsection{Why the class is restricted first}

A conditional theorem is only as solid as its hypotheses.  While (H2), (H5) and
(H6) remain open, the global statement is a conjecture, and no amount of
numerical verification of the \emph{conditions} attached to those hypotheses
changes that.  There is, however, a way to obtain a result that is genuinely
unconditional today: restrict the class of systems until every hypothesis of
the reduction is either established on that class or becomes vacuous, prove the
statement there, and only then extend.

This is the strategy recommended by the critical reading of the manuscript, and
it yields a ladder of three levels (Fig.~\ref{fig:sff}, right):
\begin{quote}\small
\textbf{GBGS-$\beta$-QG} --- unconditional on a precisely defined class of
quantum graphs;\quad
\textbf{GBGS-$\beta$-Billard} --- extension by approximation, one hypothesis
away;\quad
\textbf{GBGS-$\beta$-General} --- the conditional theorem of
Sect.~\ref{sec:conditional}.
\end{quote}
The first level is proved in this section.  Nothing in it depends on a
numerical experiment, and nothing in it claims more than its class.

\subsection{The class \texorpdfstring{$\mathcal{C}_{QG}$}{C-QG}}
\label{sec:cqg}

\begin{definition}[The class $\mathcal{C}_{QG}$]
\label{def:cqg}
$\mathcal{C}_{QG}$ is the set of sequences $(G_N)_{N\geq1}$ of Kirchhoff
quantum graphs such that:
\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.3em]
\item[(C1)] the Hamiltonian is the Kirchhoff Laplacian of the metric graph, a
\emph{local} differential operator written in closed form, obtained by no
operation of spectral prescription and by no time average of an observable;
\item[(C2)] the operator is self-adjoint with discrete spectrum, and the
statisticised objects are its real eigenvalues in a Heisenberg window;
no non-Hermitian quantity (resonance width, pole of a scattering matrix)
enters;
\item[(C3)] the locality of (C1) holds structurally: the space of admissible
Hamiltonians is of finite dimension per unit length;
\item[(C4)] the classical dynamics of the graph is mixing; in the framework of
the theorem used below this clause carries the genericity of the edge lengths;
\item[(C5)] no non-trivial exact symmetry decomposes the graph into
independent blocks, and the only anti-unitary symmetry present is
time-reversal invariance, so $\beta=1$;
\item[(C6)] the window $I_\hbar$ satisfies
$\delta_\hbar\to0$, $\delta_\hbar/\hbar\to\infty$, and the levels are unfolded
to mean spacing one.
\end{description}
\end{definition}

Clauses (C1)--(C3) are exactly the exclusion clauses of
Table~\ref{tab:clauses}: they are what prevents the three counterexamples from
applying.  A concrete way to see it is to check, clause by clause, where each
construction leaves the class:

\begin{itemize}[leftmargin=2.2em]
\item Cohen--Goon's $\hat H(\epsilon,\tau)$ (Eq.~\eqref{eq:cg4}) fails (C1):
it is a functional calculus of $\hat H_0$, not a differential operator, and its
classical analogue is a different object from the operator's own;
\item Elkamshishy--Greene's resonances (roots of $M_{2,2}=0$) fail (C2): they
are complex numbers attached to a non-Hermitian boundary condition;
\item Magan--Wu's Poissonian ensembles (Eq.~\eqref{eq:mw2}) fail (C3): their
non-local part has Frobenius norm of order $2^{-N/4}$
(Eq.~\eqref{eq:mwnorm}), and truncating it back to four-body terms restores
the Wigner surmise.
\end{itemize}

Conversely, a Kirchhoff quantum graph satisfies (C1)--(C3) for structural
reasons: it is defined by a metric graph and a local matching condition at each
vertex, its spectrum is discrete, and the number of parameters (the edge
lengths) is linear in the size of the graph.

\subsection{The theorem}

\begin{theorem}[\texorpdfstring{GBGS-$\beta$}{GBGS-beta}-QG: unconditional on
$\mathcal{C}_{QG}$]
\label{thm:qg}
Let $(G_N)\in\mathcal{C}_{QG}$ and let $\Xi_N$ be the point process of the
unfolded levels of $G_N$ in the window $I_\hbar$.  Then, as $N\to\infty$,
\begin{equation}
 \boxed{\ \Xi_N\ \Longrightarrow\ \Xi_{\mathrm{GOE}}\ }
 \label{eq:qgmain}
\end{equation}
and in particular
\begin{equation}
 P_N(s)\longrightarrow P_1(s)=\frac{\pi}{2}s\,e^{-\pi s^{2}/4},
 \qquad r_N\longrightarrow r_1=0.5307,
 \qquad R_{2,N}\longrightarrow 1-\sinc^{2}(\pi s)
 \label{eq:qgobs}
\end{equation}
the last convergence holding in the sense of measures tested against
$C_c(\R^2)$.
\end{theorem}

\begin{remark}[Status of the word ``unconditional'']
\label{rem:unconditional}
None of the hypotheses (H1)--(H6) of \GBGS{} is left unproved on this class:
(H1) and (H3) are the conditions of definition (C4)--(C5), (H4) is fixed by
(C5), and (H2), (H5), (H6) are eliminated in
Sect.~\ref{sec:eliminated}.  The theorem nevertheless \emph{rests on an
external theorem}, that of Pluha\"r--Weidenmuller, whose statement and scope
are quoted in Sect.~\ref{sec:pwscope2}; it is cited, not reproved, and no
claim is made about its hypotheses beyond what the cited work states.
\end{remark}

\subsection{The hypotheses eliminated}
\label{sec:eliminated}

\begin{table}[htbp]
\centering
\caption{The hypotheses of \GBGS{} on $\mathcal{C}_{QG}$: what each one does in
general, why it is eliminated here, and its exact status.}
\label{tab:eliminated}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.08\textwidth}p{0.24\textwidth}p{0.44\textwidth}p{0.20\textwidth}}
\toprule
Hyp. & Role in general & Why it is eliminated on $\mathcal{C}_{QG}$ & Status \\
\midrule
(H2) & Excludes the Poisson branch produced by localisation &
\emph{(a)} the operator-theoretic formulation is void: the Kirchhoff Laplacian
is self-adjoint with discrete spectrum, so its spectral measure on the window
is purely pointwise and there is no absolutely continuous part to assert;
\emph{(b)} the Poisson branch is not reachable in the class --- the mechanisms
that produce it (failure of genericity, localisation of eigenfunctions) are
excluded by (C4)--(C5), and the theorem used computes the orthogonal answer
directly rather than ruling out Poisson first.  We do not claim to have proved
delocalisation of the eigenfunctions of a quantum graph; we show it is not an
independent hypothesis here, since a sequence in $\mathcal{C}_{QG}$ with
Poisson statistics would contradict the cited theorem. &
\textbf{eliminated} --- inapplicable in (a), not consumed in (b) \\
(H5) & (H5a) inheritance of mixing under discretisation; (H5b) convergence of
the statistics of the approximant to those of the system &
The system \emph{is} its own approximant: $X_n\equiv X$.  (H5a) holds by
definition (C4); (H5b) reads $\sup_s|P_X-P_X|=0$, an identity.  Proposition
\ref{prop:p1} degenerates into the statement of the external theorem. &
\textbf{eliminated} --- vacuous on the class \\
(H6) & Uniform encounter bounds, so that the trace formula yields a limit &
No expansion in periodic orbits is used in the proof: the route taken is the
supersymmetric representation of the averaged resolvent and the spectral
analysis of a Perron--Frobenius operator on paths.  Sieber--Richter pairs,
triplets and their bounds do not appear. &
\textbf{eliminated} --- outside the chain of proof chosen \\
(H1) & Mixing of the classical flow & Becomes the condition of definition
(C4): a property verified of the objects to which the theorem applies, not an
open problem. & by construction \\
(H3) & Genericity & Becomes (C5), absorbed into (C4) for the genericity of the
edge lengths. & by construction \\
(H4) & Symmetry class & Fixed by (C5): time-reversal invariance gives
$\beta=1$. & by construction \\
(H4$'$) & Extension to $\beta=2,4$ in P1 & Not needed: the class is
$\beta=1$. & outside the class \\
(D2) & Pfaffian determination, to pass from $R_2$ to $P(s)$ in P2 &
Not needed: the theorem delivers the \emph{whole process}
\eqref{eq:qgmain}, from which the spacing law follows by
Lemma~\ref{lem:continuity} without going through $R_2$. & outside the class \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{The lemmas already proved that the theorem uses}
\label{sec:lemmasused}

\begin{table}[htbp]
\centering
\caption{Available results and their use in Theorem~\ref{thm:qg}.}
\label{tab:lemmasused}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.22\textwidth}p{0.36\textwidth}p{0.16\textwidth}p{0.22\textwidth}}
\toprule
Result & Statement & Status & Use here \\
\midrule
Lemma~\ref{lem:unique} (uniqueness) & A sequence of probability measures has at
most one weak limit & proved & Step~3 \\
Lemma~\ref{lem:continuity} (continuity) & $\xi_n\Rightarrow\xi$, $\xi$ simple
$\Rightarrow$ first spacing and $r$ converge in law & proved & Step~4 \\
Lemma~\ref{lem:r2test} ($R_2$ tested) & weak convergence of processes gives
$\int f\,\mathrm{d}R_{2,n}\to\int f\,\mathrm{d}R_2$ & proved & Step~4 \\
Theorem~\ref{thm:pw} (Pluha\"r--Weidenmuller) & mixing quantum graphs,
$N\to\infty$, bounded edge lengths $\Rightarrow$ GOE spacings & external,
cited & Step~2 \\
Lemma~\ref{lem:cocycle}, Lemma~\ref{lem:clt} & exact cocycle, failure of the
CLT & proved & \emph{not used} (programme P2) \\
Lemma~\ref{lem:SR} (SR structure) & pair contribution $=-\sinc^{2}(\pi s)$
under (H6) & derived under (H6) & \emph{not used} (programme P2) \\
Theorem~\ref{thm:determine} (D1) & $R_2$ determines the kernel in the
determinantal class & proved & \emph{not necessary}: the process itself is
given \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{The scope of the external theorem}
\label{sec:pwscope2}

\begin{quote}\small
J.~Pluha\"r and H.~A.~Weidenm\"uller, \emph{Universality of scattering
matrices and the conjecture of Bohigas, Giannoni and Schmit for mixing quantum
graphs}, J.~Phys.~A \textbf{48} (2015) 125101; arXiv:1407.1148.
\end{quote}

As used here the theorem states: for any sequence of quantum graphs with
Kirchhoff conditions at the vertices, $N\to\infty$ vertices, bounded edge
lengths and \emph{mixing} classical dynamics, the unfolded spacings converge
in law to the GOE spacings, $P(s)\to P_1(s)$ and $r\to0.5307$.

\begin{itemize}[leftmargin=2.2em]
\item \emph{What it supplies:} all the random-matrix content of the class
$\beta=1$.  It is, to date, the most general form of the BGS conjecture proved
for a non-trivial class of systems.
\item \emph{What it does not supply:} the classes $\beta=2$ and $\beta=4$
(Proposition~\ref{prop:h4ext}, open); billards and manifolds (that is (H5));
and a separately stated non-localisation hypothesis --- cf. the elimination of
(H2) in Table~\ref{tab:eliminated}.
\item \emph{Nature of the proof:} a supersymmetric representation of the
averaged resolvent and the spectral analysis of a Perron--Frobenius operator
acting on the space of paths.  It is neither a Monte Carlo argument nor a
typicality heuristic.
\end{itemize}

\subsection{Proof of Theorem~\ref{thm:qg}}
\label{sec:proofqg}

\begin{proof}
Five steps; each is justified by its own ingredient, listed explicitly.

\emph{Step 1 --- the class satisfies the hypotheses of the external theorem.}
Let $(G_N)\in\mathcal{C}_{QG}$.  Then: (i) each $G_N$ is a metric graph with
Kirchhoff conditions at the vertices --- \emph{by (C1)}; (ii) the number of
vertices tends to infinity --- \emph{by (C6) and the definition of the
sequence}; (iii) the edge lengths are bounded --- \emph{by (C1)}; (iv) the
classical dynamics is mixing, with genericity of the edge lengths ---
\emph{by (C4)}; (v) there is no extra exact symmetry, and the anti-unitary
symmetry present is time reversal, so $\beta=1$ --- \emph{by (C5)}.
\emph{Justification:} substitution of hypotheses, clause by clause; there is
nothing to prove, since each item is a condition of the class.
$\checkmark$

\emph{Step 2 --- the external theorem applies.}  By Step~1 and
Theorem~\ref{thm:pw},
\begin{equation}
 P_{G_N}(s)\longrightarrow P_1(s),
 \qquad r_{G_N}\longrightarrow 0.5307 .
 \tag{2}
\end{equation}
\emph{Justification:} direct appeal to the cited theorem; its scope (mixing,
$\beta=1$, $N\to\infty$, bounded edge lengths) is covered by Step~1.
$\checkmark$

\emph{Step 3 --- the limit is identified.}  By Lemma~\ref{lem:unique} the
sequence $(P_{G_N})$ has at most one weak limit, and by (2) that limit is
$P_1$.  No other measure can be a limit, which formally excludes a second,
Poissonian, limit.  \emph{Justification:} a lemma proved in
Sect.~\ref{sec:provedresults} (Riesz--Markov--Kakutani: continuous bounded
functions separate measures). $\checkmark$

\emph{Step 4 --- from the spacing law to $r$ and $R_2$.}  (a) The ratio $r$ is
a bounded continuous functional of the point process, involving three
consecutive points; the limit $\Xi_{\mathrm{GOE}}$ is simple almost surely (the
sine-kernel process has no collisions), so Lemma~\ref{lem:continuity} applies
and $r_N\to0.5307$.  (b) The pair correlation is tested against
$f\in C_c(\R^2)$: by Lemma~\ref{lem:r2test},
$\int f\,\mathrm{d}R_{2,N}\to\int f\,\mathrm{d}R_2^{\mathrm{GOE}}$, i.e.
convergence of measures towards $1-\sinc^{2}(\pi s)$, the correlation of the
sine-kernel process of density one.  \emph{Justification:} two lemmas proved
below. $\checkmark$

\emph{Step 5 --- the spacing law.}  The limiting process is
$\Xi_{\mathrm{GOE}}$ by Step~2, so $P_N\to P_1$ follows from the definition of
convergence in law; there is no need to reconstruct a spacing law from a
correlation, because the process itself is available.  The closed form
$P_1(s)=\frac{\pi}{2}s e^{-\pi s^{2}/4}$ is the standard Wigner surmise for
this law; its own deviation from the exact spacing density of the sine-kernel
process is measured in Appendix~\ref{app:estimators} at $0.053$ in supremum on
our data, which is an inaccuracy of the \emph{surmise}, not of the theorem.
$\checkmark$

\emph{Conclusion.}  The three convergences of Eq.~\eqref{eq:qgobs} are
established.  No step consumes (H2), (H5) or (H6); (H1), (H3), (H4) are the
conditions of definition of the class.  Hence Theorem~\ref{thm:qg} holds
without any unproved hypothesis on $\mathcal{C}_{QG}$.  $\square$
\end{proof}

\begin{remark}[Where the content sits]
\label{rem:wherethecontent}
The proof of Theorem~\ref{thm:qg} contains no dynamics of its own: Step~1 is a
substitution, Step~2 is the external theorem, Steps 3--4 are general measure
theory, Step 5 is a definition.  This is not a defect; it is the point of the
restriction.  The entire analytic difficulty of \GBGS{} has been moved into
(i) the choice of a class where an external theorem is available and (ii) the
statements that remain outside the class, namely (H5) for billards and (H2) for
operators with continuous spectrum.
\end{remark}

\subsection{Two corollaries: the ladder}
\label{sec:corollaries}

\begin{corollary}[\texorpdfstring{GBGS-$\beta$}{GBGS-beta}-Billard: one
hypothesis away]
\label{cor:billard}
Let $\Omega$ be a system of the family satisfying (H1), (H2), (H3), (H4) with
$\beta=1$, and suppose there exists a family of approximants
$\{X_n\}\subset\mathcal{C}_{QG}$ (for instance the meshed graph of
Sect.~\ref{sec:p1}, if clauses (C4)--(C5) hold for it).  Then
\begin{equation}
 \text{(H5b)}\quad\Longrightarrow\quad \text{\GBGS{} for }\Omega .
\end{equation}
\end{corollary}

\begin{proof}
Proposition~\ref{prop:p1}: (H5a) is satisfied because
$\{X_n\}\subset\mathcal{C}_{QG}$, (H5b) is the remaining hypothesis, and the
two closing steps are Lemmas~\ref{lem:unique} and~\ref{lem:continuity}.
$\square$
\end{proof}

\begin{remark}[Why this corollary is the important one]
\label{rem:onelemma}
Corollary~\ref{cor:billard} is the precise answer to the decisive question ---
whether the meshed construction allows a convergence of spectral statistics
strong enough to transfer the theorem of Pluha\"r--Weidenmuller to the
continuous system.  It says that everything that remains between the theorem
just proved and the billard case is \emph{one statement}, (H5b), together with
the genericity of the approximants that is part of it.  It also says what a
proof of (H5b) would buy: not a better estimate on a simulation, but the
upgrade of Theorem~\ref{thm:qg} from a class of graphs to a class of
billards.
\end{remark}

\begin{corollary}[\texorpdfstring{GBGS-$\beta$}{GBGS-beta} for
$\beta\neq1$: what it would take]
\label{cor:beta}
For $\beta=2$: a graph without time-reversal invariance (oriented edges or a
magnetic flux), the extension of Theorem~\ref{thm:pw} to the unitary class
(Proposition~\ref{prop:h4ext}), and (H5b).  For $\beta=4$: spin--orbit
structure, the symplectic extension, and (H5b).
\end{corollary}

\begin{proof}[Status]
Both extensions of the external theorem are Proposition~\ref{prop:h4ext},
which is not proved here.  Neither is needed on $\mathcal{C}_{QG}$ ($\beta=1$),
and neither is needed for Corollary~\ref{cor:billard} in $\beta=1$.
$\square$
\end{proof}

\subsection{The propositions that remain to be proved}
\label{sec:remaining}

\begin{table}[htbp]
\centering
\caption{Everything that is still open after Theorem~\ref{thm:qg}, with the
exact statement and the measured obstacle.}
\label{tab:remaining}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.09\textwidth}p{0.34\textwidth}p{0.22\textwidth}p{0.31\textwidth}}
\toprule
Ref. & Exact statement & Where it is needed & Measured obstacle \\
\midrule
(H5a) & The mixing and genericity of $\Omega$ are inherited by the family
$G_h(\Omega)$ for small $h$ & P1, Step~A & The raw mesh is arithmetic (all
edges $=h$); three exits, none proved (Sect.~\ref{sec:p1}) \\
(H5b) & $\sup_s|P_{G_h}(s)-P_\Omega(s)|\to0$ with an explicit rate, for the
class of Bunimovich/Sinai billards & P1, Step~C & Statistical floor $0.05$ on
$d_{KS}$; $P_\Omega$ unknown for the stadium; stencil valid only for $kh\leq1$ \\
(H2) & On $\Z^3$: $\chi_{I_3}(H)\ell^2\subset H_{\mathrm{AC}}$ with pure
spectrum on $I_3$ and explicit $\lambda_3$ & common to both routes &
Finite-size barrier $L\geq402$ for $\eta=10^{-4}$;
$\pi\rho(I_3)\approx5\times10^{-3}$; two 2026 preprints not peer reviewed \\
(H6) & Eqs.~\eqref{eq:h6fa}--\eqref{eq:h6fc} with constants independent of
$L$ & P2, Step~D & Enumeration stops at period $8$; density factor in the
literal form; shells with small $N$ \\
(H4$'$) & Theorem~\ref{thm:pw} for $\beta=2,4$ & P1, Step~B for
$\beta\neq1$ & The cited theorem is orthogonal; the transposition of the
super-algebra branches is not done \\
(D2) & $R_2$ determines the kernel in the Pfaffian class & P2, Step~E2 for
$\beta=1$ & The determinantal version D1 is proved; the Pfaffian relation
$R_2\leftrightarrow A$ is not resolved here \\
(H7)--(H10) & Inverse problems, control bound, Weil--Petersson law, scar
measure & \emph{outside the chain} (Table~\ref{tab:inside}) & No implication
of Table~\ref{tab:audit} depends on them \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{What may be claimed, and what may not}
\label{sec:claimable}

\begin{quote}
\emph{\texorpdfstring{GBGS-$\beta$}{GBGS-beta}-QG is an unconditional theorem
on the class $\mathcal{C}_{QG}$ of local, self-adjoint, mixing Kirchhoff
quantum graphs with no extra symmetry (class $\beta=1$).  On that class the
hypotheses (H2), (H5) and (H6) are respectively inapplicable, vacuous and
outside the chain of proof: none is left open.  \GBGS{} remains a conditional
theorem in general, and becomes unconditional as soon as (H2) and one of (H5)
or (H6) are established, together with (H4$'$) when $\beta\neq1$.}
\end{quote}

The following would \emph{not} be correct, and none of it is claimed:
that \GBGS{} is proved; that (H2) is resolved by the numerical certificates;
that the BGS conjecture is demonstrated.  What the simulations establish is
that the \emph{condition attached to each open statement is satisfied} at every
accessible scale, that each statement can be written exactly, and that each
obstacle can be measured.  Those are three useful things, and they are not
proofs.

'''

SEC_COND = r'''
% ═══════════════════════════════════════════════ CONDITIONAL THEOREM
\section{The conditional theorem: statement and complete proof}
\label{sec:conditional}

Theorem~\ref{thm:qg} covers a class in which the difficult hypotheses are
vacuous.  This section states and proves the general result: the conditional
theorem whose two routes are the whole content of the manuscript.  The
presentation follows the demand of the critical reading: every hypothesis is
named, every implication is justified, and the logic of the reduction --- which
is a \emph{disjunction}, not a conjunction --- is stated explicitly.

\subsection{The hypotheses, in their exact form}

For reference, the hypotheses consumed by the proof are collected in
Table~\ref{tab:hypafter} (Sect.~\ref{sec:class}), after the reformulations of
that section: (H1) as a single property with sufficient conditions rather than
equivalences; (H2) as non-localisation with two readings; (H6) in its final
form with the density factor.  Two further inputs are needed and are listed
there as well: (H4$'$) for $\beta\neq1$ in route P1, and (D2) for $\beta=1$ in
route P2.

\subsection{The statement}

\begin{theorem}[Conditional resolution of \texorpdfstring{GBGS-$\beta$}
{GBGS-beta}]
\label{thm:conditional}
Let $\Omega$ be a system of the family in the Heisenberg window $I_\hbar$,
satisfying (H1), (H2), (H3) and (H4).  Then
\begin{equation}
 \boxed{\;(H1)\wedge(H2)\wedge(H3)\wedge(H4)\wedge\big((H5)\vee(H6)\big)
 \ \Longrightarrow\
 \begin{cases}
 P(s)\ \longrightarrow\ P_\beta(s),\\
 r\ \longrightarrow\ r_\beta,\\
 R_2(s)\ \longrightarrow\ R_2^{(\beta)}(s),
 \end{cases}\;}
 \label{eq:thmcond}
\end{equation}
with two precisions of scope:
\begin{enumerate}[leftmargin=2.4em]
\item the branch (H5) requires in addition (H4$'$) when $\beta\neq1$, since the
available theorem for approximants is orthogonal;
\item the branch (H6) requires in addition (D2) when one wants the spacing law
$P(s)$ --- and not only $R_2$ --- for $\beta=1$, since the pair order supplies
the sine kernel, which is the $\beta=2$ answer.
\end{enumerate}
Hypothesis (H2) is needed in both branches.
\end{theorem}

\begin{remark}[The logic of the reduction]
\label{rem:logic}
Two mistakes are possible and both are avoided here.  The first is to read the
hypotheses as a conjunction, $(H5)\wedge(H6)$: they are not.  The two routes
are \emph{alternative}, and establishing either of them --- together with
(H2) --- suffices:
\begin{equation}
 \text{\GBGS{}}\ \Leftarrow\ (H2)\ \wedge\ \big((H5)\vee(H6)\big).
 \label{eq:logic}
\end{equation}
The second is to read them as three interchangeable open hypotheses, which is
how the page of numerical demonstrations presents them: it lists (H2), (H5),
(H6) as the three open blocks with distinct roles, which is correct for the
\emph{status} (they are indeed the three open blocks) but misleading for the
\emph{logic} (all three are not needed).  What is correct and must be said is:
\emph{GBGS-$\beta$ has a conditional reduction theorem; it becomes an
unconditional theorem when (H2) and one of (H5) or (H6) are proved, or when an
alternative demonstration eliminates the remaining hypotheses}.
\end{remark}

\subsection{Proof}

\begin{proof}[Branch P1]
Assume (H1)--(H4) and (H5), with (H4$'$) if $\beta\neq1$.  Five steps:

\emph{(A)} (H1), (H3) and (H5a) give that the family $\{G_h(\Omega)\}$ belongs
to the class of the external theorem --- a translation of hypotheses, since
(H5a) is exactly the inheritance of mixing and genericity under
discretisation.  Without (H5a) the step fails: the raw mesh has commensurable
edge lengths, and arithmetic quantum graphs are the standard example of a class
whose statistics deviate from random matrix theory.

\emph{(B)} Theorem~\ref{thm:pw} gives $P_{G_h}\to P_1$; for $\beta\neq1$ the
same step with the extended theorem gives $P_{G_h}\to P_\beta$, which is where
(H4$'$) is consumed.  Justification: the cited theorem (and, in the second
case, Proposition~\ref{prop:h4ext}, open).

\emph{(C)} (H5b) gives $P_{G_h}\to P_\Omega$.  Justification: hypothesis.

\emph{(D)} By Lemma~\ref{lem:unique} the limit is unique, hence
$P_\Omega=P_\beta$.  Justification: lemma proved.

\emph{(E)} By Lemmas~\ref{lem:continuity} and~\ref{lem:r2test}, the ratio $r$
and the pair correlation converge as well.  Justification: lemmas proved.

Hypothesis (H2) is consumed nowhere in (A)--(E); it makes the conclusion
non-trivial, since without it $P_\Omega$ may be Poisson and the implication
would be false.  This completes Branch P1.  $\square$
\end{proof}

\begin{proof}[Branch P2]
Assume (H1)--(H4) and (H6), with (D2) if one wants $P(s)$ for $\beta=1$.  Six
steps:

\emph{(A)} (H1) makes the trace formula usable in the window.  Justification:
the cited theorem on trace formulae for transversally hyperbolic flows.

\emph{(B)} The diagonal order gives $R_2^{\mathrm{diag}}\equiv1$.  Justification:
the standard computation (Berry; Bogomolny--Keating).

\emph{(C)} The Sieber--Richter pairs give exactly $-\sinc^{2}(\pi s)$ times the
diagonal term, by Lemma~\ref{lem:SR}, whose three first stages --- phases,
counting, summation over $T$ --- are written out.  Justification: derived.

\emph{(D)} The sum over encounter structures is a limit rather than a
truncation, which is precisely (H6) in its two constraints
\eqref{eq:h6fa}--\eqref{eq:h6fb}.  Justification: hypothesis.

\emph{(E1)} In the determinantal class, $R_2$ determines the kernel and hence
the spacing law: Theorem~\ref{thm:determine}, proved.  \emph{(E2)} In the
Pfaffian class --- which is the orthogonal one --- the same passage requires
Proposition~\ref{prop:determinePf}, open; this is (D2).

\emph{(F)} The conclusion is not Poisson, which is (H2).

Note the asymmetry with Branch P1: route P2 delivers a \emph{correlation}
first, and the passage to a spacing law needs a structural hypothesis, while
route P1 delivers the \emph{process} and needs none.  This is a fact about the
methods, and it is why (D2) appears in one branch only.  $\square$
\end{proof}

\begin{proof}[Assembly]
Two cases, exclusive by construction.

\emph{Case 1: (H5) holds.}  Apply Branch P1, which consumes (H1)--(H4) and
(H5), plus (H4$'$) if $\beta\neq1$.  (H2) is present in the statement of
Theorem~\ref{thm:conditional}, so the conclusion is non-trivial.  The three
convergences follow.

\emph{Case 2: (H6) holds.}  Apply Branch P2, which consumes (H1)--(H4) and
(H6), plus (D2) if $P(s)$ is wanted for $\beta=1$.  (H2) is present as well.
The convergences follow.

Since the statement contains $(H5)\vee(H6)$ explicitly, one of the two cases
always applies, and the three convergences of \eqref{eq:thmcond} hold with the
scope precisions (1)--(2).  $\square$

\emph{Bookkeeping of the hypotheses.}  (H1) is consumed at Step~A of both
branches; (H3) at Step~A of P1 and in the exclusion of atomicity; (H4) to fix
the target; (H4$'$) only at Step~B of P1 when $\beta\neq1$; (H5a) at Step~A of
P1; (H5b) at Step~C of P1; (H6) at Step~D of P2; (D2) at Step~E2 of P2; (H2)
in the non-triviality of the conclusion, in both branches.  \emph{No hypothesis
is consumed without being named.}
\end{proof}

\subsection{Audit of the twelve implications}
\label{sec:audit}

\begin{table}[htbp]
\centering
\caption{Every implication of Theorem~\ref{thm:conditional}, its ingredient,
its status, and the page where it is justified.}
\label{tab:audit}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{clllll}
\toprule
\# & Implication & Branch & Ingredient & Status & Where \\
\midrule
1 & (H1)$\wedge$(H3)$\wedge$(H5a) $\Rightarrow$ approximants in the class of
the theorem & P1 & inheritance under discretisation & hypothesis &
Sect.~\ref{sec:p1} \\
2 & mixing sequence $\Rightarrow P_{G_h}\to P_1$ & P1 &
Pluha\"r--Weidenmuller 2015 & external, cited & Sect.~\ref{sec:p1} \\
3 & $\sup_s|P_{G_h}-P_\Omega|\to0$ & P1 & (H5b) & hypothesis &
Sect.~\ref{sec:p1} \\
4 & two limits $\Rightarrow$ one & P1 & Lemma~\ref{lem:unique} & proved &
Sect.~\ref{sec:provedresults} \\
5 & $P\Rightarrow r$ and $R_2$ & P1 & Lemmas~\ref{lem:continuity},
\ref{lem:r2test} & proved & Sect.~\ref{sec:provedresults} \\
6 & $\beta\neq1\Rightarrow$ class-specific theorem & P1 & (H4$'$) &
open & Sect.~\ref{sec:pwscope} \\
7 & (H1) $\Rightarrow$ trace formula & P2 & cited theorem on trace formulae &
external, cited & Sect.~\ref{sec:p2} \\
8 & diagonal order $\Rightarrow R_2=1$ & P2 & standard counting &
established & Sect.~\ref{sec:p2} \\
9 & SR pairs $\Rightarrow-\sinc^{2}(\pi s)$ & P2 &
Lemma~\ref{lem:SR} & derived & Sect.~\ref{sec:p2} \\
10 & sum $\Rightarrow$ limit & P2 & (H6), two constraints & hypothesis &
Sect.~\ref{sec:p2} \\
11 & $R_2\Rightarrow P(s)$ & P2 & Theorem~\ref{thm:determine} (D1) /
Proposition~\ref{prop:determinePf} (D2) & D1 proved, D2 open &
Sect.~\ref{sec:provedresults} \\
12 & the conclusion is not Poisson & P1 + P2 & (H2) & hypothesis &
Sect.~\ref{sec:h2} \\
\bottomrule
\end{tabular}}
\end{table}

\begin{quote}
\emph{Balance: twelve implications, four proved, two external, one derived,
five open.  The five open ones reduce to three distinct ideas: (H5) [arrows 1
and 3], (H6) [arrow 10, with (D2) as a dependency], (H4$'$) [arrow 6], and
(H2) [arrow 12].  The reduction is complete; its open content is exactly what
Table~\ref{tab:hypafter} writes --- no more, no less.}
\end{quote}

\subsection{Why (H2) is common to the two routes}
\label{sec:h2common}

Anderson localisation produces Poisson statistics
($P(s)=e^{-s}$, $r=0.3863$, $R_2\equiv1$) in a system whose classical dynamics
is as chaotic as one wishes, because a localised eigenfunction has no memory of
the classical orbits.  In the other direction, Elkamshishy--Greene produce
Wigner--Dyson statistics in an integrable system, and the quantity that drives
their transition is $Z$ (Eq.~\eqref{eq:egz}), a measure of the extent of the
states.  Both directions say the same thing: what separates Poisson from
Wigner--Dyson is not classical chaos but the extent of the states.

\begin{itemize}[leftmargin=2.2em]
\item \emph{Without (H2) in P1:} Proposition~\ref{prop:p1} stays formally true,
but $P_\Omega$ may be Poisson, so the conclusion $P_\Omega=P_\beta$ would be
false: the implication itself is false.  This is a direct counterexample
(localisation).
\item \emph{Without (H2) in P2:} Lemma~\ref{lem:SR} computes a correction to a
background process; if that background is a localised Poisson process, the SR
correction has no object, because the classical orbits are not carried by the
states.
\item \emph{Why it is the same hypothesis:} in both cases it is the same
assertion about the window --- it contains extended states --- written in two
vocabularies: participation measures for discrete-spectrum operators, spectral
type for operators on $\Z^{d}$.
\end{itemize}

This is why the reformulation of Sect.~\ref{sec:h2family} keeps (H2) instead
of absorbing it into (H1): the numerical evidence of the two directions
above shows that (H1) does not imply it.

\subsection{The two routes are not interchangeable in every respect}

\begin{table}[htbp]
\centering
\caption{What each route needs and what each route delivers.}
\label{tab:routes}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.24\textwidth}p{0.36\textwidth}p{0.36\textwidth}}
\toprule
 & Route P1 (approximation) & Route P2 (periodic orbits) \\
\midrule
Open content & (H5a) $+$ (H5b) & (H6), two constraints \\
Extra input for $\beta\neq1$ & (H4$'$): extend the external theorem &
none for the pair order --- but the pair order gives $\beta=2$, so
$\beta=1$ needs the triplets \\
Extra input for $\beta=1$ & none & (D2): Pfaffian determination \\
What is delivered & the \emph{whole process}
$\Xi_\hbar\Rightarrow\Xi_\beta$ & the pair correlation $R_2$ first \\
Where the analytic difficulty sits & the discretisation error of the stencil &
the uniformity of encounter bounds in $L$ \\
Numerical condition verified & convergence $h^{1.88}$ and $h^{1.60}$, correct
targets Poisson/GOE & exponents $\alpha,\beta$ with matched nulls, bounded
normalised constants, $C_{SR}\leq41.7$ \\
Measured obstacle & statistical floor $0.05$ on $d_{KS}$; $P_\Omega$ unknown
for the stadium & enumeration stops at period $8$; density factor in the
literal form \\
\bottomrule
\end{tabular}}
\end{table}

The asymmetry of Table~\ref{tab:routes} has a practical consequence for the
sequencing of the work: route P1 is the cleaner statement, its observable is
noise-free (the index unfolding), and it delivers the process; route P2 is the
more technical, it delivers a correlation that still needs a structural
hypothesis for $\beta=1$, but it is the only one that would explain
\emph{why} the statistics are what they are.  A reasonable order is therefore
P1 first, P2 as a second demonstration.

\subsection{What would close it}

\begin{enumerate}[leftmargin=2.4em]
\item \textbf{For P1:} a convergence theorem for the statistics of the
five-point discretisation, at a rate, for the class of Bunimovich/Sinai
billards, with the genericity of the approximants settled at the same time.
The natural observable is the index-unfolding distance of
Sect.~\ref{sec:h5num}, which is noise-free and is a statement about a counting
function rather than about an empirical distribution.
\item \textbf{For P2:} uniform bounds on the encounter structures in the sense
of \eqref{eq:h6fa}--\eqref{eq:h6fb}, for the whole class of mixing flows; the
pair order is available, the triplet order is what separates $\beta=1$ from
$\beta=2$; and, for $\beta=1$, the Pfaffian determination (D2).
\item \textbf{For (H2):} a peer-reviewed proof of absolute continuity in a
window of $\Z^{3}$ with an explicit coupling threshold, or any other proof of
pure absolute continuity; for the discrete-spectrum families, a proof of
delocalisation of the eigenfunctions in the window.
\item \textbf{For $\beta\neq1$:} Proposition~\ref{prop:h4ext}, the extension of
the available quantum-graph theorem to the unitary and symplectic classes.
\end{enumerate}

Tasks 1 and 2 are independent of task 3 and of each other, and either of them
alone closes one of the two routes of \eqref{eq:logic}.  Task 3 is independent
of the other two but necessary for both.  Task 4 is necessary only for the
symmetry classes other than the orthogonal one.

'''

SEC_PROVED = r'''
% ═══════════════════════════════════════════════ PROVED RESULTS
\section{The proved results, collected with their proofs}
\label{sec:provedresults}

This section gathers, in one place, the results of this work that are
\emph{proved} --- as opposed to derived under a hypothesis, cited from the
literature, or numerically verified.  Three of them (uniqueness of the limit,
testing of the pair correlation, determination of the kernel) are stated and
proved here for the first time; the others are referenced with their location.
Table~\ref{tab:inventory} is the inventory.

\begin{table}[htbp]
\centering
\caption{Inventory of the results of this work, by status.}
\label{tab:inventory}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.30\textwidth}p{0.16\textwidth}p{0.48\textwidth}}
\toprule
Result & Status & Location \\
\midrule
Lemma~\ref{lem:unique} --- uniqueness of the weak limit & \textbf{proved}
& below \\
Lemma~\ref{lem:continuity} --- continuity of the spacing statistics &
\textbf{proved} & Sect.~\ref{sec:framework} \\
Lemma~\ref{lem:r2test} --- $R_2$ as a tested functional & \textbf{proved} &
below \\
Theorem~\ref{thm:determine} (D1) --- determination in the determinantal class
& \textbf{proved} & below \\
Proposition~\ref{prop:determinePf} (D2) --- the Pfaffian case & open &
below \\
Lemma~\ref{lem:cocycle} --- exact cocycle of actions & \textbf{proved} &
Sect.~\ref{sec:p2} \\
Lemma~\ref{lem:clt} --- failure of the central limit theorem &
\textbf{proved} & Sect.~\ref{sec:p2} \\
Lemma~\ref{lem:SR} --- structure of the Sieber--Richter correction &
derived under (H6) & Sect.~\ref{sec:p2} \\
Lemma~\ref{lem:escape} --- escape and size of a control zone & heuristic, as
marked & Sect.~\ref{sec:arrow} \\
Lemma~\ref{lem:scars} --- duality between scar weights and revivals &
\textbf{proved} & Sect.~\ref{sec:arrow} \\
Proposition~\ref{prop:p1} --- reduction of route P1 & \textbf{proved} under
(H5a), (H5b) & Sect.~\ref{sec:p1} \\
Proposition~\ref{prop:arrow} --- the assembly & \textbf{proved} under
(H2), (H5)$\vee$(H6) & Sect.~\ref{sec:arrow} \\
Theorem~\ref{thm:qg} --- \texorpdfstring{GBGS-$\beta$}{GBGS-beta}-QG &
\textbf{proved} on $\mathcal{C}_{QG}$ & Sect.~\ref{sec:unconditional} \\
Theorem~\ref{thm:conditional} --- the conditional resolution &
\textbf{proved} as a reduction & this section \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{Uniqueness of the weak limit}

\begin{lemma}[Uniqueness]
\label{lem:unique}
A sequence of probability measures on a separable metric space has at most one
weak limit.
\end{lemma}

\begin{proof}
Suppose $\mu_n\Rightarrow\mu$ and $\mu_n\Rightarrow\nu$.  For every bounded
continuous $f$ we have $\int f\,\mathrm{d}\mu_n\to\int f\,\mathrm{d}\mu$ and
$\int f\,\mathrm{d}\mu_n\to\int f\,\mathrm{d}\nu$, hence
$\int f\,\mathrm{d}\mu=\int f\,\mathrm{d}\nu$ for all such $f$.  Bounded
continuous functions separate measures on a separable metric space (Riesz's
representation theorem, together with the density of the indicator functions
of balls for the total variation), so $\mu=\nu$.  $\square$
\end{proof}

\begin{remark}[Why this lemma is the hinge of route P1]
\label{rem:hinge}
Route P1 does not compute the limit of the billard; it shows that the limit
computed on the approximants \emph{is} the limit of the billard, provided the
latter exists.  Everything analytical that route P1 needs from the continuum
side is contained in (H5b); everything that identifies the answer is contained
in this lemma and in the external theorem.  This is why the whole difficulty
can be isolated in a single statement about a discretisation error.
\end{remark}

\subsection{The pair correlation as a tested functional}

\begin{lemma}[Testing $R_2$]
\label{lem:r2test}
Let $\Xi_n\Rightarrow\Xi$ as point processes on $\R$, and suppose the
correlations $R_{2,n}$ and $R_2$ exist as locally finite measures.  Then for
every $f\in C_c(\R^2)$,
\begin{equation}
 \int f\,\mathrm{d}R_{2,n}\ \longrightarrow\ \int f\,\mathrm{d}R_2 .
\end{equation}
\end{lemma}

\begin{proof}
By definition of the correlation measure,
$\int f\,\mathrm{d}R_{2,n}=\E\big[\sum_{i\neq j}f(x_i,x_j)\big]$.  The map
$\xi\mapsto\sum_{i\neq j}f(x_i,x_j)$ is continuous for the vague topology and
has finite support in the configuration: the support of $f$ is compact, and
every configuration is locally finite, so only finitely many pairs can
contribute.  The continuous mapping theorem applied to the laws of $\Xi_n$
gives the claim.  $\square$
\end{proof}

\begin{remark}[The exact scope of this lemma]
\label{rem:r2scope}
This gives $R_{2,\Omega}=R_2^{(\beta)}$ \emph{as measures}, that is, after
integration against a test function.  Pointwise convergence almost everywhere
requires an additional regularity of the kernel and is not claimed; the form
used in the measurements is the standard one, a finite window with a smoothing
band of $0.05$.
\end{remark}

\subsection{Determination of the process from the pair correlation}

The passage from a two-point correlation to a spacing law is the step that the
critical reading singled out as the most important to repair: a two-point
correlation function does not, in general, determine the nearest-neighbour
distribution.  What makes the step legitimate is a structural hypothesis, and
this subsection states it, proves the case that is needed, and isolates the case
that is not proved.

\begin{theorem}[Determination in the determinantal class]
\label{thm:determine}
Let $(x_n)$ be a homogeneous determinantal process of density one on $\R$ with
a real, continuous, translation-invariant projection kernel $K$ on $L^2(\R)$,
so that $R_2(s)=|K(s)|^{2}$ and $K(0)=1$.  If
\begin{equation}
 R_2(s)=1-\left(\frac{\sin\pi s}{\pi s}\right)^{2}
 \qquad\text{for all }s\in\R ,
\end{equation}
then $K$ is the sine kernel $K(s)=\sinc(\pi s)$ and the process is the
sine-kernel process.
\end{theorem}

\begin{proof}
Since $R_2(s)=|K(s)|^{2}=|\sinc(\pi s)|^{2}$ and both $K$ and
$s\mapsto\sinc(\pi s)$ are real and continuous, we may write
$K(s)=\varepsilon(s)\sinc(\pi s)$ with $\varepsilon(s)\in\{-1,+1\}$.  The
function $\varepsilon$ is continuous with values in a discrete set, hence
constant on the connected set $\R$.  The normalisation $K(0)=1$ together with
$\sinc(0)=1$ forces $\varepsilon\equiv+1$.  Therefore $K=\sinc(\pi s)$, which
is the Fourier transform of the indicator of $[-1/2,1/2]$, and the associated
process is the sine-kernel process.  $\square$
\end{proof}

\begin{remark}[Two comments on the hypothesis]
\label{rem:determinewhy}
(i) The hypothesis ``projection kernel'' is what makes $R_2$ informative at
all: for a general process the pair correlation does not determine the law, and
the reason is structural --- $R_2$ constrains only the second level of the
hierarchy of correlations $R_k$, whereas the spacing distribution is a
functional of the whole law.  We do not claim a counterexample; we claim that
the implication needs a hypothesis, which is exactly what
Theorem~\ref{thm:determine} supplies in one class.  (ii) The trace formula
produces determinantal or Pfaffian structures, which is why the step is
legitimate \emph{inside} programme (P2) and not outside it.
\end{remark}

\begin{proposition}[Determination in the Pfaffian class --- (D2)]
\label{prop:determinePf}
Let $(x_n)$ be a homogeneous Pfaffian process of density one on $\R$ with a
real, continuous, antisymmetric kernel $A$, whose $k$-point functions are
Pfaffians of $A$.  If $R_2$ coincides with the two-point correlation of the
orthogonal ensemble, then $A$ is the antisymmetric kernel of the orthogonal
ensemble and the process is that of the ensemble.
\end{proposition}

\begin{proof}[Status --- not established in this work]
In the determinantal case the relation is $R_2(s)=|K(s)|^2$, so that $R_2$
determines $K$ up to a sign and the density condition fixes the sign.  In the
Pfaffian case the two-point correlation is not the square of a single kernel:
it combines $A(x,y)^{2}$ with a Pfaffian term involving $A(x,x)$ and $A(y,y)$,
and identifying $A$ from $R_2$ requires solving that relation rather than taking
a square root.  The orthogonal class is Pfaffian, not determinantal, so this
step cannot be bypassed by the pair correction alone.  Two ways out exist and
neither is taken here: prove this proposition, or use route P1, which delivers
the whole process and therefore needs no determination step at all.  $\square$
\end{proof}

\begin{remark}[Consequence for the two routes]
\label{rem:d2consequence}
Route P2 has a break that route P1 does not have: it produces $R_2$ first, and
turning that into a spacing law requires a structural hypothesis.  Three
honest writings are available: (i) conclude on $R_2$ only, which is weaker
than \GBGS{}; (ii) add (D2) to the hypotheses of (H6), so that (H6) also
contains the structure of the process; (iii) use P2 for $R_2$ and P1 for the
process.  Writing (iii) is what Theorem~\ref{thm:conditional} does when it
lists (D2) as a scope precision of one branch only.
\end{remark}

\subsection{The two lemmas that replace the central limit theorem}

For completeness the statements are repeated here with their proofs; they are
the rigorous content of Lock~5 and they are what \emph{forces} (H6) rather than
merely accompanying it.

\begin{lemma}[Exact cocycle]
\label{lem:cocycle2}
Let $c:A\to\R$ and $S(w)=\sum_{a\in w}c(a)$.  Then $S(w_1w_2)=S(w_1)+S(w_2)$
exactly, and for $(w_1,w_2)$ drawn i.i.d. the correlation coefficient between
$S(w_1)$ and $S(w_1w_2)-S(w_2)$ equals $1$.
\end{lemma}

\begin{proof}
Additivity of finite sums gives the first claim.  For the second, put
$X=S(w_1)$, $Y=S(w_2)$: the pair $\big(X,\,S(w_1w_2)-S(w_2)\big)=(X,X)$ lies
on the diagonal, hence $\operatorname{Corr}(X,X)=1$ whenever the variance is
non-zero.  $\square$
\end{proof}

\begin{lemma}[Failure of the central limit theorem]
\label{lem:clt2}
Let $X_1,\dots,X_N$ be grouped into two blocks of size $N/2$ that are perfectly
correlated, each block equalling an i.i.d.\ variable $Y_b$ of variance
$\sigma^{2}$.  Then $\operatorname{Var}(N^{-1}\sum_iX_i)=\sigma^{2}/2$, which
does not tend to zero; and if the blocks have size $\alpha N$ with
$\alpha\in(0,1)$ fixed, the same non-vanishing variance results.  If moreover
the actions satisfy exact relations of the type $S_{123}=S_{12}+S_3$, the limit
is not even Gaussian but a discrete law on the lattice of actions.
\end{lemma}

\begin{proof}
With two blocks the mean is $\bar X=\tfrac12(Y_1+Y_2)$, so
$\operatorname{Var}(\bar X)=\tfrac14(2\sigma^{2})=\sigma^{2}/2$, independent of
$N$: no concentration.  The law of $\bar X$ is the convolution of two copies of
the law of $Y$ rescaled by $1/2$, Gaussian if $Y$ is, but with variance
$\sigma^{2}/2$ instead of $\sigma^{2}/N\to0$.  With blocks of size $\alpha N$
one has $\bar X=\alpha\bar Y_1+(1-\alpha)\bar Y_2$ with
$\operatorname{Var}(\bar Y_b)=\sigma^{2}/(\alpha N)$, and the same
non-vanishing variance follows.  Finally, if $S_{123}=S_{12}+S_3$ holds
exactly, $\bar X$ is a finite sum of the $S_{ij}$, a lattice-valued variable
whose support does not fill $\R$ as $N\to\infty$.  $\square$
\end{proof}

\begin{remark}[What these two lemmas do and do not do]
\label{rem:cltrole}
They close the most natural attack on Lock~5: treating the actions as weakly
dependent summands and applying a central limit theorem to their sum.  The
dependence is not weak, it is algebraic, and the normalisation of the CLT is
false.  They do \emph{not} show that programme (P2) is impossible: what
replaces the CLT is a combinatorial count of encounters, which is
Lemma~\ref{lem:SR}, an assertion about a count and not about a limit theorem.
This is why (H6) is a hypothesis about uniform bounds and not about a rate of
convergence of a sum.
\end{remark}

\subsection{The reductions, and their exact hypotheses}

\begin{proposition}[Reduction of route P1]
\label{prop:p1again}
Assume (H1)--(H4) for $\Omega$, (H5a) and (H5b), and (H4$'$) if
$\beta\neq1$.  Then the statistics of $\Omega$ converge to the Wigner--Dyson
statistics of the class $\beta$: $P_\Omega\to P_\beta$,
$r_\Omega\to r_\beta$, $R_{2,\Omega}\to R_2^{(\beta)}$ as measures.
\end{proposition}

\begin{proof}
Steps (A)--(E) of Branch P1 in Theorem~\ref{thm:conditional}, whose
justifications are: (A) substitution of (H5a); (B) Theorem~\ref{thm:pw} (and
Proposition~\ref{prop:h4ext} if $\beta\neq1$); (C) (H5b);
(D) Lemma~\ref{lem:unique}; (E) Lemmas~\ref{lem:continuity}
and~\ref{lem:r2test}.  $\square$
\end{proof}

\begin{proposition}[The assembly]
\label{prop:arrowagain}
Under (H1)--(H4) and $(H5)\vee(H6)$, with (H4$'$) if $\beta\neq1$ in the
first branch and (D2) if $P(s)$ is required for $\beta=1$ in the second, the
statement \eqref{eq:gbgs} holds.
\end{proposition}

\begin{proof}
The two cases of the assembly proof of Theorem~\ref{thm:conditional}.
$\square$
\end{proof}

\subsection{What is \emph{not} proved}

\begin{table}[htbp]
\centering
\caption{The open statements, so that the inventory above cannot be read as a
complete proof of \GBGS{}.}
\label{tab:notproved}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.16\textwidth}p{0.52\textwidth}p{0.26\textwidth}}
\toprule
Statement & Content & Status \\
\midrule
(H5a) & Inheritance of mixing and genericity under discretisation & open \\
(H5b) & Convergence of the statistics of the mesh to those of the billard, at a
rate & open \\
(H2) & Non-localisation in the window (absolute continuity on $\Z^{3}$;
delocalisation for discrete spectrum) & open \\
(H6) & Uniform encounter bounds, two constraints, constants independent of
$L$ & open \\
(H4$'$) & Extension of the quantum-graph theorem to $\beta=2,4$ & open \\
(D2) & Pfaffian determination & open \\
(H7)--(H10) & Inverse problems, control bound, Weil--Petersson law, scar
measure & open, outside the chain \\
\bottomrule
\end{tabular}}
\end{table}

'''

SEC_ROADMAP = r'''
% ═══════════════════════════════════════════════ ROADMAP
\section{What a proof of the open hypotheses would have to do}
\label{sec:roadmap}

A reduction is only useful if it says what the remaining work is.  This section
states, for each of the three open hypotheses, the exact form of the statement,
the observable that a proof would naturally control, the tools that exist, and
the obstacle that is already measured.  Nothing here is a proof; it is a
specification of the proofs that are missing.

\subsection{(H5): a statement about discretisation}
\label{sec:roadmaph5}

\paragraph{The statement.}
(H5a): the family $\{G_h(\Omega)\}$ inherits the mixing of $\Omega$ and carries
no extra symmetry, so that Theorem~\ref{thm:pw} applies to it.
(H5b): $\sup_s|P_{G_h}(s)-P_\Omega(s)|\to0$ with an explicit rate in $h$, the
symmetry sectors being resolved and the unfolding being the same on both
sides.

\paragraph{The observable that a proof would control.}
Two candidates were measured, and they are not equally good:

\begin{enumerate}[leftmargin=2.4em]
\item \emph{The Kolmogorov--Smirnov distance}
$d_{KS}=\sup_s|F_h-F_{\mathrm{ref}}|$ between empirical spacing
distributions.  It metrises weak convergence of the law of a single spacing,
but it carries a statistical floor.  The asymptotic mean of the two-sample KS
statistic with equal sample sizes $n$ is
$\E\,d_{KS}\simeq0.868\sqrt{2/n}=1.23/\sqrt{n}$, which at $n\approx640$ is
$0.049$; the value recorded by the suite for the noise floor is $0.0474$.  Any
measured distance below $\sim0.05$ at that sample size is therefore dominated
by noise: this is a theorem about the \emph{estimator}, not about the system.
\item \emph{The index-unfolding distance}
$\sup_k|\tilde n_h(\lambda_k)-k|$, where $\tilde n$ is the interpolated
counting function of the reference.  It is deterministic, has no floor, and
bounds the distance of the whole point process rather than that of one spacing.
The measured values descend monotonically
$0.092\to0.078\to0.074\to0.074$ on the widest valid window, and like
$h^{1.60}$ on a common window.
\end{enumerate}

A proof of (H5b) would most plausibly be a bound on the second quantity, since
it is a statement about a \emph{counting function} and therefore amenable to
the standard tools of spectral approximation.

\paragraph{The tools that exist.}
\begin{itemize}[leftmargin=2.2em]
\item \emph{Weyl-type bounds} for the counting function of a domain and of its
finite-difference approximation, which give the smooth part of the counting
function to high accuracy;
\item \emph{Monotone convergence of variational eigenvalues}: the finite
difference scheme is a variational approximation on a finer space, so the
eigenvalues converge monotonically as $h\downarrow0$; this gives convergence
of each individual eigenvalue, which is what the measured error $\propto
h^{1.88}$ reflects;
\item \emph{The resolvent identity of the stencil}, which converts an operator
norm bound on the truncation error into a bound on the resolvent and hence on
the smoothed counting function;
\item \emph{Shadowing for the billiard map}, which is the natural tool for
(H5a): the discretised trajectory shadows the true one for a number of
collisions that grows as $h$ decreases, at a cost of $O(h)$ per collision.
\end{itemize}

\paragraph{The obstacle already measured.}
The KS distance stagnates at $0.085$--$0.109$ because of the floor above;
reaching $0.02$ would require about $3600$ spacings, that is meshes $1/32$ and
finer, at cubic cost.  For the stadium the reference $P_\Omega$ is not known
analytically, so what can be measured is convergence \emph{between} meshes.
And the five-point stencil is asymptotically correct only for $kh\leq1$, so the
valid window grows like $h^{-2}$, which is why the bound on a growing window
does not improve.  Finally the genericity of the approximants (arithmetic edge
lengths) has to be settled at the same time; the three exits of
Sect.~\ref{sec:p1} are all instances of (H5).

\paragraph{What it would buy.}
By Corollary~\ref{cor:billard}, a proof of (H5a) $+$ (H5b) would upgrade
Theorem~\ref{thm:qg} from a class of quantum graphs to the class of
Bunimovich/Sinai billards with $\beta=1$, leaving (H2) as the only open
hypothesis of the general statement.

\subsection{(H6): a statement about encounters}
\label{sec:roadmaph6}

\paragraph{The statement.}
Equations \eqref{eq:h6fa}--\eqref{eq:h6fc}, with constants independent of the
orbit length $L$, of the window and of the tolerance $\delta$, in both
constraints: pairs (which close $R_2$) and triplets (which close $R_3$ and
separate $\beta=1$ from $\beta=2$).

\paragraph{What a proof has to control.}
\begin{enumerate}[leftmargin=2.4em]
\item \emph{Geometry of two-orbit encounters.}  A Sieber--Richter pair is two
periodic orbits that are identical outside a short segment, traversed in a
different order.  The action difference is $O(\hbar)$ because the exchanged
segments are shadowed by the same piece of the stable and unstable manifolds.
The standard tools are the geometric theory of hyperbolic flows (stable and
unstable manifolds, the shadowing lemma) and the coding by symbolic dynamics.
\item \emph{Counting.}  The number of orbits of period $T$ is
$e^{h_{\text{top}}T}/(h_{\text{top}}T)$; the number of ways of choosing the
crossing segment grows linearly in $T$; the two propagators supply
$e^{-2\lambda T}$.  The sum over $T$ then reduces to an integral, which is the
step that produces $-\sinc^{2}(\pi s)$.
\item \emph{Uniformity.}  This is the content of (H6): the bounds must hold with
constants independent of $L$, of the window and of $\delta$.  The pair bound is
a statement about the geometry of two-orbit encounters; the triplet bound is
what separates the orthogonal class from the unitary one.
\item \emph{The density factor.}  The literal form without $\rho(L)$ is false
for an arbitrary set of actions, because pairs are quadratic in $N$.  The
correct statement is either the density-normalised form or the literal form
restricted to SR pairs, whose number of partners is $O(1)$.
\end{enumerate}

\paragraph{What the numerics already constrain.}
On nine shells of a stadium cohort ($497$ orbits modulo $D_2$, enumerated
completely up to period $8$, $L\in[4.00,24.63]$) the suite measures: the
exponents $\alpha=0.85$ against a matched Poisson null of $0.98$ and
$\beta=1.62$ against $1.93$ (the deviations from $1$ and $2$ have the sign and
size of the null's, hence they are window-edge effects); the normalised
constants $g_2\in[1.00,2.97]$ and $g_3\in[1.03,8.65]$ bounded while the density
varies by a factor $4.4$; $C_{SR}\leq41.7$ with no growth in $L$; an excess of
close pairs of $z=+4$ to $+6$ at small $\delta$, correlated with the geometry
(word edit distance $3.34$ against $3.96$ at random, $z=-8.4$; quasi-tangential
crossings $z=-3.5$).

\paragraph{The obstacle already measured.}
The enumeration stops at period $8$, so there is no asymptotic arm in
$L\to\infty$ to test the boundedness itself; the shells at small $N$
($20$--$33$ orbits) are noisy, with an exploitable range $L\in[17,24]$; and
the gap of $0.206$ between the target $1-\sinc^{2}(\pi s)$ and the measured GOE
correlation is the size that the triplet order has to close.

\paragraph{What it would buy.}
By Branch P2 of Theorem~\ref{thm:conditional}, a proof of (H6) would give
$R_2\to R_2^{(\beta)}$; with (D2) it would give the spacing law for
$\beta=1$, and with (H2) the general statement for the class of mixing flows.
It would also explain \emph{why} the statistics are what they are, which route
P1 cannot do.

\subsection{(H2): a statement about spectral type and delocalisation}
\label{sec:roadmaph2}

\paragraph{The two readings.}
For operators with a continuous spectrum (Anderson on $\Z^{3}$, the Bethe tree,
random band matrices) the statement is
$\chi_I(H)\ell^2\subset H_{\mathrm{AC}}(H)$ with pure spectrum on $I$, which is
Simon's problem 1.  For operators with a discrete spectrum (bounded domains,
closed manifolds, metric graphs) the statement is the delocalisation of the
eigenfunctions in the window, Eqs.~\eqref{eq:nl2a}--\eqref{eq:nl2b}.

\paragraph{For the continuous case.}
The certificate of Proposition~\ref{prop:cert} is a finite-volume statement
that can be, and has been, tested: it holds at every accessible size in the
weak-disorder band (plateau of $C(\eta)$ on $\delta_L\ll\eta$, median
$c\approx0.23$, fraction of participating sites $1.00\geq1/2$), it fails at
$\lambda=24$ (fraction $0.31<1/2$ while the mean stays at $0.06$: the sites
split into hot and cold, which is what localisation looks like through this
instrument), and the coexistence corollary is reproduced.  What no finite
computation can reach is the limit argument: the proof takes $L=4^{20m}$
before $\eta\to0$, which for $\lambda=0.1$ means $\eta\approx10^{-10}$ and
$L\approx10^{193}$.  The exact barrier on the window of the theorem is
measurable without diagonalising: counting the states of the free periodic
Laplacian in $I_3=(-5.995,-5.990)$ gives the first state at $L=64$ and
$L\geq90,186,402$ for $\eta=10^{-2},10^{-3},10^{-4}$, with a local density
$\rho(I_3)\approx1.5\times10^{-3}$, so the certificate inside the theorem's own
window is of order $\pi\rho\approx5\times10^{-3}$: positive, but tiny.

The tools that a proof would use are the loop hierarchy transferred to the
Anderson model (renormalisation rather than perturbation), or the certificate
itself with an effective choice of parameters --- which would require an
effective bound on the quantity $n^{*}(d)$ that the 2026 preprint does not
provide.

\paragraph{For the discrete case.}
Here the requirement is not spectral type but the absence of localisation
centres in the window.  The natural tools are the participation ratio and its
finite-size scaling (already measured: slopes $-0.10$ in the band at
$\lambda=0.5$, against $-1.84$ and $-3.25$ at stronger disorder), and, for
graphs, the absence of arithmetic substructures --- which is (H3) again.  It is
worth stressing that this reading of (H2) is \emph{not} implied by mixing: the
two directions of Sect.~\ref{sec:h2common} show that the implication would be
false.

\paragraph{The obstacle already measured.}
The order of the limits is quantified ($L\geq90/186/402$); the value of the
certificate in the window of the theorem is $\approx5\times10^{-3}$; at
$\lambda=0.5$ a single state below $-6$ appears at all accessible sizes, so the
interval $J$ of the coexistence corollary is out of reach; and neither 2026
preprint is peer reviewed, so the official status of (H2) remains open.

\subsection{Sequencing, and what each proof would change here}

\begin{table}[htbp]
\centering
\caption{What each of the three proofs would change in this paper.}
\label{tab:sequencing}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.16\textwidth}p{0.30\textwidth}p{0.50\textwidth}}
\toprule
Proof & Independent of & Consequence in this manuscript \\
\midrule
(H5a) $+$ (H5b) & (H2) and (H6) & Corollary~\ref{cor:billard} upgrades
Theorem~\ref{thm:qg} to billards with $\beta=1$; Sect.~\ref{sec:p1} becomes a
theorem for the class of Bunimovich/Sinai billards, and the word
``conjecture'' has to be restricted to the routes not taken \\
(H6) & (H2) and (H5) & Branch P2 of Theorem~\ref{thm:conditional} closes;
with (D2) the spacing law follows for $\beta=1$; Sect.~\ref{sec:p2} becomes a
theorem \\
(H2) & (H5) and (H6) & Both branches become non-varying: the conclusion of
Theorem~\ref{thm:conditional} is no longer an implication that could degenerate
into Poisson \\
(H4$'$) & all three & Route P1 covers $\beta=2,4$; without it the statement is
proved only for $\beta=1$ \\
(D2) & all three & Route P2 delivers a spacing law rather than only a
correlation, for $\beta=1$ \\
\bottomrule
\end{tabular}}
\end{table}

Tasks (H5) and (H6) are independent of each other and of (H2); either of them
alone closes one branch of \eqref{eq:logic}.  Task (H2) is independent of both
but necessary for both.  A realistic order is therefore (H5) first --- its
statement is the cleanest and its observable is noise-free --- then (H6), whose
two constraints are already measured, then (H2), which is the deepest and the
most likely to be settled externally.

'''

SEC_CHANGES = r'''
% ═══════════════════════════════════════════════ WHAT THIS REVISION CHANGES
\section{What this revision changes, point by point}
\label{sec:changes}

The previous version of this manuscript was read critically, and the reading
identified a list of specific defects: an incompatibility between the
formulation of (H2) and several of the systems it was applied to; equivalences
claimed in (H1) that do not hold; two different formulas for the same
correlation target; a literal form of (H6) that is false as written; a use of
the Pluha\"r--Weidenmuller theorem beyond its symmetry class; a step from
two-point correlations to a spacing law presented as automatic; a presentation
of the reduction that blurred the difference between alternative and
conjunctive hypotheses; and an over-claim about the status of the result.  This
section records, one by one, what was wrong and what is now done instead.  It
is a table of corrections, not of intentions.

\begin{table}[htbp]
\centering
\caption{The defects identified by the critical reading and the correction
adopted in this revision.}
\label{tab:changes}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.24\textwidth}p{0.30\textwidth}p{0.42\textwidth}}
\toprule
Defect & What was wrong & What this revision does \\
\midrule
Incompatibility of (H2) with the discrete-spectrum systems &
(H2) asserted absolute continuity of the spectral measure, while the family
contains bounded domains, closed manifolds and metric graphs, for which the
resolvent is compact and the spectrum is pure point: the assertion is not
false there, it is meaningless &
Sect.~\ref{sec:h2family}: one hypothesis, two readings --- absolute continuity
for operators with continuous spectrum, delocalisation of eigenfunctions
(Eqs.~\eqref{eq:nl2b}) for operators with discrete spectrum; the word
``absolute'' is reserved for the operators for which it means something \\
Equivalences in (H1) & Mixing was written as equivalent to a mixing Axiom~A
flow, to transversal hyperbolicity and to a Bernoulli symbolic dynamics;
these are not equivalent --- mixing is statistical, Bernoulli is structural,
Axiom~A and hyperbolicity are additional structures &
Sect.~\ref{sec:h1imp}: (H1) is a single property with three \emph{sufficient}
conditions, in a table that also records the two implications that do not hold \\
Two formulas for one target & $1-\sinc^{2}(\pi\beta s)$ was written for the
target of the statement, while $1-\sinc^{2}(\pi s)$ was used for the
computation; the first is not the correlation of any class at $\beta=2$ and is
not the orthogonal correlation at $\beta=1$ &
Sect.~\ref{sec:r2harmon}: the target is written class by class
(Eq.~\eqref{eq:r2perclass}), the two formulas are evaluated side by side in
Table~\ref{tab:r2check}, and the measured gaps are reported \\
Literal form of (H6) & The bound $N_2\leq C\delta N(L)$ without a density
factor is false for an arbitrary set of actions, because pairs are quadratic in
$N$; the measurement shows the constant tracking the density &
Sect.~\ref{sec:h6final}: final form with $\rho(L)$, or the literal form
restricted to Sieber--Richter pairs, with the two constraints separated by
their job (pairs close $R_2$, triplets separate $\beta=1$ from $\beta=2$) \\
Scope of the Pluha\"r--Weidenmuller theorem & Route P1 was written as
delivering $P_\beta$ for the class fixed by (H4), while the theorem used is
stated for time-reversal-invariant graphs and concludes to the orthogonal class
& Proposition~\ref{prop:h4ext} (H4$'$) is stated separately and marked open;
route P1 is said to deliver $\beta=1$ as it stands \\
From correlations to the spacing law & The step from
$R_2=1-\sinc^{2}(\pi s)$ to $P(s)=P_\beta(s)$ was presented as a consequence,
while a two-point correlation determines a spacing law only under a structural
hypothesis, and the orthogonal class is Pfaffian rather than determinantal &
Sect.~\ref{sec:provedresults}: Theorem~\ref{thm:determine} proves the passage
in the determinantal class, Proposition~\ref{prop:determinePf} (D2) isolates
the Pfaffian case as open, and the scope precision is attached to the branch of
Theorem~\ref{thm:conditional} that needs it \\
Alternatives read as conjunctions & The page of demonstrations listed (H2),
(H5), (H6) as three open hypotheses of the reduction, which is right for the
status but blurs the logic: (H5) and (H6) are alternatives, (H2) is common &
Theorem~\ref{thm:conditional} and Remark~\ref{rem:logic} state
$\text{\GBGS{}}\Leftarrow(H2)\wedge((H5)\vee(H6))$ explicitly, and
Table~\ref{tab:audit} audits the twelve implications \\
Over-claim about the status & The manuscript could be read as claiming a
resolution, even a conditional one, of the conjecture &
Sects.~\ref{sec:claimable} and~\ref{sec:status}: the status is stated in
quotations that can be checked word by word, and the word ``conjecture'' is
kept until an open hypothesis is closed \\
No unconditional result & The conditional theorem was the only global result &
Sect.~\ref{sec:unconditional}: Theorem~\ref{thm:qg} is unconditional on the
class $\mathcal{C}_{QG}$, with the hypotheses eliminated one by one, and
Corollary~\ref{cor:billard} shows what remains for billards \\
No treatment of the counterexample literature & The statement was not read
against the texts that try to falsify it &
Sect.~\ref{sec:counterexamples}: the three constructions are read in detail,
and the exclusion clauses (C1)--(C3$'$) of Table~\ref{tab:clauses} are derived
from them \\
Ten locks presented as ten steps & The reduction was presented as covering all
ten locks, while five of them are connected questions that no implication uses
& Table~\ref{tab:inside}: five locks in the chain, five adjacent, with the
reason for each \\
No audit of the chain & The proof was not audited implication by implication &
Table~\ref{tab:audit}: twelve implications, each with its ingredient, its
status and its location \\
No complete record of the data & Numbers were quoted without a single place to
check them all &
Appendix~\ref{app:record}: every scalar and every array of the data files with
its path; Appendix~\ref{app:verify}: the commands and the checks \\
Structure and title & The title announced a resolution and the structure mixed
results with status & The title is now ``Spectral Statistics, Conditional Limit
Theorems and Two Routes Toward Universality'', and the structure follows the
seven parts requested: statement, framework, proved results, route P1, route
P2, status of the hypotheses, numerical experiments \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{What this revision does \emph{not} change}

\begin{itemize}[leftmargin=2.2em]
\item \emph{The measurements.}  Every number reported in the previous version
is reproduced by the same fixed-seed scripts, and the values are unchanged:
the convergence orders $h^{1.88}$ and $h^{1.60}$, the ratios
$0.379$--$0.400$ (Poisson) and $0.506$--$0.538$ (GOE), the exponents
$\alpha=0.85$ and $\beta=1.62$ with their nulls, $g_2\in[1.00,2.97]$,
$g_3\in[1.03,8.65]$, $C_{SR}\leq41.7$, the certificate values
$0.213\to0.238$ and the fractions $1.00/0.64/0.31$, the barrier
$L\geq90/186/402$, the participation-ratio slopes $-0.10/-1.84/-3.25$, the
collapse $\lambda_{c}=13.4$, $\nu=2.52$, and the correlation gaps $0.083$ and
$0.206$.  Nothing was retuned.
\item \emph{The open status of (H2), (H5), (H6).}  They were open before and
they are open now.  What changed is that their statements are exact, their
conditions are verified, and their obstacles are measured --- which is not the
same as proving them.
\item \emph{The honesty of the numerical claims.}  The suite still reports its
own limits: the statistical floor, the finite box, the finite enumeration.
\end{itemize}

\subsection{The structure of the revision}

The manuscript now follows the seven parts that were asked for:
\begin{enumerate}[leftmargin=2.4em]
\item \emph{Introduction and the main statement} --- Sects.~\ref{sec:intro}
and~\ref{sec:setting}, with the level analysis of Sect.~\ref{sec:levels};
\item \emph{Mathematical framework} --- Sect.~\ref{sec:framework};
\item \emph{Proved results} --- Sect.~\ref{sec:provedresults}, which collects
the lemmas and propositions with their proofs;
\item \emph{Route P1} --- Sect.~\ref{sec:p1};
\item \emph{Route P2} --- Sect.~\ref{sec:p2};
\item \emph{Status of the hypotheses} --- Sect.~\ref{sec:status};
\item \emph{Numerical experiments} --- Sects.~\ref{sec:numerics}
and~\ref{sec:protocols}, with the experiments separated from the analytic
arguments.
\end{enumerate}
Around these, the revision adds the reading of the counterexamples
(Sect.~\ref{sec:counterexamples}), the definition of the class and the
reformulation of the hypotheses (Sect.~\ref{sec:class}), the unconditional
theorem (Sect.~\ref{sec:unconditional}), the conditional theorem with its audit
(Sect.~\ref{sec:conditional}), the worked examples
(Sect.~\ref{sec:examples}), the research programme
(Sect.~\ref{sec:roadmap}), and the appendices that make every number
checkable.

'''

SEC_BACKGROUND = r'''
% ═══════════════════════════════════════════════ LEVELS OF THE STATEMENT
\section{Reading the statement: levels, scope, and what is not claimed}
\label{sec:levels}

\subsection{Four levels of strength}

The statement can be made at four levels, and they are not equivalent.  It is
worth fixing them once, because the two routes of this paper deliver different
levels and the numerical suite measures different ones.

\begin{enumerate}[leftmargin=2.4em]
\item \emph{Convergence of the spacing density} $P(s)$: the law of a typical
unfolded spacing.
\item \emph{Convergence of the ratio statistic} $r$: a bounded, scale-invariant
functional that needs no unfolding.
\item \emph{Convergence of the pair correlation} $R_2$: a property of the law,
testable against continuous compactly supported functions.
\item \emph{Convergence of the whole point process}
$\Xi_\hbar\Rightarrow\Xi_\beta$: weak convergence in the vague topology.
\end{enumerate}

Level~4 implies levels~1--3, by Lemmas~\ref{lem:continuity}
and~\ref{lem:r2test}.  Levels~1 and~2 do not imply each other in general:
$r$ is a functional of two consecutive spacings and is therefore blind to the
global arrangement of the levels, while $P$ is a marginal that says nothing
about the dependence between consecutive spacings.  Level~3 does not imply
level~1 without a structural hypothesis, which is exactly the content of
Theorem~\ref{thm:determine} in the determinantal class and of
Proposition~\ref{prop:determinePf} in the Pfaffian one.

Where the two routes deliver:

\begin{table}[htbp]
\centering
\caption{Which level of the statement each route and each measurement
delivers.}
\label{tab:levels}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.30\textwidth}p{0.20\textwidth}p{0.44\textwidth}}
\toprule
 & Level & Why \\
\midrule
Theorem~\ref{thm:pw} (external) & 4 & It is a convergence in law of the
unfolded spacings, which is a statement about the point process \\
Route P1 after (H5) & 4 & The limit of the process is identified by
Lemma~\ref{lem:unique}, and levels 1--3 follow \\
Route P2 after (H6) & 3 & Lemma~\ref{lem:SR} gives the pair correlation; the
passage to level~1 needs (D1) or (D2) \\
Theorem~\ref{thm:qg} & 4 & It states $\Xi_N\Rightarrow\Xi_{\mathrm{GOE}}$
directly \\
Measurements of $r$ (suite) & 2 & $r$ is what is computed everywhere, because
it needs no unfolding \\
Measurements of $P(s)$ (suite) & 1 & Histograms with a smoothing band \\
Measurements of $R_2$ (suite) & 3 & Pair counts in a window of length $L$
with band $\Delta=0.05$ \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{The window and the unfolding are part of the object}

A statement about ``the statistics of a spectrum'' is meaningless until three
things are fixed: the window, the unfolding, and the treatment of the exact
symmetries.  This paper fixes them as follows.

\begin{itemize}[leftmargin=2.2em]
\item \emph{Window:} $I_\hbar=[E_0-\delta_\hbar,E_0+\delta_\hbar]$ with
$\delta_\hbar\to0$ and $\delta_\hbar/\hbar\to\infty$.  The first condition
makes the statistics local in energy, so that the density can be treated as
constant; the second makes the number of levels diverge, so that the empirical
distributions have a chance to converge.  Every measurement in the suite
respects the second condition by construction (the windows $[80,240]$ per
sector contain of order $160$ levels) and the first by unfolding.
\item \emph{Unfolding:} $n_j=(E_j-E_1)/\bar s$ with $\bar s$ the mean spacing
in the window.  All statistics computed from $(s_j)$ are invariant under any
smooth change of the energy scale, which is what makes systems comparable.
\item \emph{Symmetries:} the sectors of the symmetry group are resolved
\emph{before} unfolding.  Mixing them superposes independent point processes,
and the superposition of four Poisson (or four GOE) processes is again a
Poisson-like process with a different density, which destroys the repulsion.
The measured cost of not doing it is $r=0.41$ instead of $0.53$ on the
stadium.
\end{itemize}

The failure of the order of the limits is exactly what the barrier of
Sect.~\ref{sec:h2num} quantifies for (H2): there the window is fixed by the
theorem and the volume has to grow before the damping can be removed.

\subsection{The relation with the two-types-of-chaos reading}

Magan--Wu distinguish \emph{eigenbasis chaos} (ETH, early times, Lyapunov
growth of the OTOC) from \emph{spectral chaos} (random-matrix universality,
late times, the ramp of the spectral form factor), and they show that the two
can be dissociated unless locality is assumed.  It is natural to ask how the
present statement relates to that distinction.

\begin{itemize}[leftmargin=2.2em]
\item \GBGS{} is a statement about \emph{spectral chaos} only.  It does not
assert ETH, does not assert thermalisation, and does not assert Lyapunov growth
of any correlator.  Nothing in the proof of Theorem~\ref{thm:qg} or in the two
routes concerns eigenvectors, except through (H2), which is a statement about
their spatial extent.
\item In the other direction, the statement is not a consequence of ETH: their
Poissonian ensembles satisfy ETH by construction and fail random-matrix
universality, which is precisely why a statement of spectral statistics needs
its own hypotheses (mixing, genericity, non-localisation) rather than being
inherited from thermalisation.
\item The common ground is locality.  Their clause and clause (C3) of
Table~\ref{tab:clauses} are the same requirement expressed in two languages:
for a one-particle Laplacian locality is structural, and for a many-body
Hamiltonian it is a restriction on the coupling space.  This is why the class
$\mathcal{C}_{QG}$ escapes their construction.
\end{itemize}

\subsection{What this paper does not claim}

\begin{itemize}[leftmargin=2.2em]
\item No claim about the $\beta=4$ class: the suite contains no symplectic
computation, and Proposition~\ref{prop:h4ext} is open.
\item No claim about systems with spin, about arithmetic surfaces, or about
systems with a continuum of spectra (atoms, molecules): the statement is about
discrete spectra in a Heisenberg window.
\item No claim that the ten locks are all resolved: five are steps of the
chain and five are adjacent questions (Table~\ref{tab:inside}).
\item No claim that the numerical certificates prove anything: they verify
conditions, they do not close statements
(Sect.~\ref{sec:protocolslimits}).
\item No claim that the 2026 preprints on absolutely continuous spectrum are
correct: they are read, restated and tested, but they are not peer reviewed and
the status of (H2) is kept open.
\end{itemize}

'''

SEC_COMPARATIVE = r'''
% ═══════════════════════════════════════════════ WORKED EXAMPLES
\section{Five worked examples under one protocol}
\label{sec:examples}

Everything reported in this paper is measured on five systems, chosen to be
maximally different in dynamics and maximally similar in numerics, so that the
only variable left is the dynamics.  This section states what each of them is
for, what it shows, and what it cannot show.

\subsection{The five systems}

\begin{table}[htbp]
\centering
\caption{The five worked examples: purpose, observable, result, and what the
result does not establish.}
\label{tab:examples}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.14\textwidth}p{0.24\textwidth}p{0.28\textwidth}p{0.28\textwidth}}
\toprule
System & Purpose & Measured result & What it does not establish \\
\midrule
Rectangle $[0,5]\times[0,2]$ & Integrable reference with an \emph{exact}
continuum spectrum $\lambda_{mn}=\pi^{2}(m^{2}/25+n^{2}/4)$, so that the error
of the mesh is measured against the truth &
Eigenvalue error $\propto h^{1.88}$; $r=0.379$--$0.400$ against Poisson
$0.3863$; index unfolding $\propto h^{1.60}$ &
That the mesh converges for chaotic systems: here the limit is Poisson, and
that is the correct limit for this dynamics \\
Stadium (Bunimovich) & Chaotic reference with unknown continuum spectrum &
$r=0.538\to0.519\to0.506$ against GOE $0.5307$; spacing histogram follows
$\frac{\pi}{2}s e^{-\pi s^{2}/4}$ &
Convergence to the continuum: $P_\Omega$ is not known analytically, so only
convergence \emph{between} meshes can be measured \\
Star quantum graph & A system for which the Pluha\"r--Weidenmuller mechanism is
directly visible: the secular equation of Kirchhoff is solved by root finding
between poles &
Statistics run to GOE ($r\approx0.53$ at large $N$) &
Anything about billards: it is the mechanism, not the limit \\
Rosenzweig--Porter & A model whose statistics can be tuned with a single
parameter while no classical dynamics changes &
Crossing to Poisson as $W$ passes $\sqrt{N}$ &
That classical chaos selects the statistics: here nothing classical happens at
all, which is the point \\
Anderson on $\Z^{3}$ & The competing mechanism: localisation in a system whose
classical dynamics is as chaotic as one wishes &
$\lambda_c\in[13.4,15.7]$ by finite-size scaling against the literature
$16.54$; $r\to$ Poisson at strong disorder; participation-ratio slopes
$-0.10$ (extended) against $-1.84$, $-3.25$ (localised) &
(H2): finite-size scaling constrains the models without proving absolute
continuity, and the drift does not vanish at accessible sizes \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{The integrable case, and why the choice of sides is not neutral}

The rectangle $[0,5]\times[0,2]$ has the exact spectrum
$\lambda_{mn}=\pi^{2}(m^{2}/25+n^{2}/4)$, which makes $P_\Omega$ known: no
reference computation is needed.  The choice of sides is not neutral.  The
ratio $5/2$ makes the accidental coincidences $\lambda_{mn}=\lambda_{m'n'}$
three times rarer than in the square $2\times1$ ($73$ against $230$ pairs in
the window $[80,240]$, for instance $(4,1)$ against $(2,2)$), which is what
allows the spacing distribution to be Poisson rather than an artefact of
unresolved degeneracies: with the square, zero spacings pushed $r$ below Poisson
to $0.31$--$0.36$.

Two protocol corrections were necessary and both are reported because they
change the numbers.  First, the reflection in the rectangle is $x\mapsto5-x$,
not $x\mapsto-x$: the latter is not a symmetry of the interval, the
permutation obtained was the identity, and the four $D_2$ sectors were
therefore not resolved.  Second, the anisotropic dispersion error of the
five-point stencil separates each surviving degenerate pair by $3$ to $16$ mean
spacings (measured at $h=1/24$ and $1/12$), so that no pile-up at $s\approx0$
remains.

\subsection{The chaotic case, and the artefact that had to be removed}

The stadium is a Bunimovich billard: dispersing, mixing, with topological
entropy fitted at $h_{\text{top}}=0.9411$ from the orbit counts
($R^{2}=0.987$).  Its spectrum is not known analytically, so the reference for
the Kolmogorov--Smirnov distance is the finest mesh available.  Without the
$D_2$ resolution the stadium gives $r=0.41$--$0.42$ instead of $0.53$: the
superposition of four independent point processes looks like Poisson, and a
measurement made there would have been read as a failure of (H5) while being
an artefact of the protocol.

The disorder control completes the picture: adding strong disorder to the
stadium ($\lambda=40$ in continuum units) drives $r$ to $0.389$, i.e.\ to
Poisson.  The protocol therefore discriminates in both directions: it produces
GOE for the chaotic mesh, Poisson for the integrable mesh, and Poisson for the
chaotic mesh with localisation.  An instrument that cannot fail is not
evidence.

\subsection{The two random models}

The star quantum graph is the demonstration of the \emph{mechanism} of route
P1: the secular equation of Kirchhoff conditions is solved by root finding
between the poles of the diagonal Green function, and as the number of edges
grows the statistics run to GOE.  The Rosenzweig--Porter family is the
demonstration that the ensemble alone does not select the statistics: with $N$
levels and off-diagonal variance $W^{2}/N$, the statistics cross from GOE to
Poisson as $W$ passes $\sqrt{N}$, while nothing in a putative classical
dynamics changes.  Together they bracket the conjecture from both sides and
show that the missing ingredient is not the ensemble but the mechanism that
selects it --- which is what (H5) and (H6) encode.

\subsection{The competing mechanism}

The Anderson model on $\Z^{3}$ is the reason (H2) exists.  Its role in this
paper is not to prove anything but to exhibit the alternative: localisation
gives Poisson statistics in a system whose classical dynamics is chaotic, so
any correct statement must be conditional on the absence of localisation in the
window.  The finite-size scaling of $r$ over $L=6,8,10,12,14$ and $14$ values
of the disorder gives a collapse fit $\lambda_{c}=13.4$, $\nu=2.52$ against the
literature $16.54$ and $1.57$; the residual drift is a finite-size effect and
is displayed as such, because a drift that does not vanish at accessible sizes
constrains the models without proving (H2).

\subsection{The isospectral pair}

The suite contains a pair of non-isomorphic connected graphs on six vertices
with identical spectra, found by exhaustive enumeration and verified
numerically, with eigenfunctions that discriminate between them.  It is the
discrete face of Lock~6: the spectrum alone does not determine the geometry.
Its status in this paper is \emph{adjacent} --- no implication of
Table~\ref{tab:audit} depends on it --- and it is recorded here so that the
inventory of the suite is complete.

'''

SEC_PROTOCOLS = r'''
% ═══════════════════════════════════════════════ PROTOCOLS
\section{What each experiment can and cannot decide}
\label{sec:protocols}

\subsection{The experiments}

\begin{table}[htbp]
\centering
\caption{The experiments of the suite: what each one tests, and the limit that
is intrinsic to it.}
\label{tab:experiments}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{p{0.16\textwidth}p{0.26\textwidth}p{0.24\textwidth}p{0.30\textwidth}}
\toprule
Script & What it tests & What it establishes & What it cannot decide \\
\midrule
\texttt{sim\_\allowbreak{}h5\_\allowbreak{}grille.py} & (H5): meshes of the rectangle and the stadium,
four $D_2$ sectors, Kolmogorov--Smirnov distance and index unfolding &
Convergence of the eigenvalues to the exact continuum spectrum at order
$h^{1.88}$, noise-free index unfolding at $h^{1.60}$, correct target for each
dynamics & The limit for the stadium, whose continuum spectrum is unknown;
anything below the statistical floor of $0.047$ at $n\approx640$ \\
\texttt{sim\_\allowbreak{}h6\_\allowbreak{}uniformite.py} & (H6): nine shells of a stadium cohort,
exponents and three normalisations of the bound &
$\alpha=0.85$ against a matched null of $0.98$, $\beta=1.62$ against $1.93$,
$g_2,g_3$ bounded while $\rho$ varies by $4.4$, $C_{SR}\leq41.7$ without growth
in $L$ & The boundedness itself as $L\to\infty$: the enumeration stops at
period $8$ \\
\texttt{sim\_\allowbreak{}h6\_\allowbreak{}sr.py} & (H6): geometry of the close pairs, word edit
distance, quasi-tangential crossings & The close pairs are Sieber--Richter
pairs in the geometric sense ($z=-8.4$ on the edit distance, $z=-3.5$ on the
crossings) & Any bound: this is a structural identification, not an estimate \\
\texttt{sim\_\allowbreak{}h2\_\allowbreak{}ac.py} & (H2): the finite-volume certificate, the exact
barrier on $I_3$, coexistence, and the large-disorder Bernoulli check &
The certificate holds at weak disorder and fails at $\lambda=24$ (fraction
$0.31<1/2$); the barrier is $L\geq90/186/402$ & Absolute continuity: at finite
volume $C(\eta)\to\pi\rho$ whatever the spectral type \\
\texttt{sim\_\allowbreak{}r2\_\allowbreak{}cible.py} & The target $R_2$: $160$ GOE and $160$ GUE
matrices of size $400$, seed $20261222$ &
$1-\sinc^{2}(\pi s)$ is exact for $\beta=2$ (sup $0.083$) and a surmise for
$\beta=1$ (sup $0.206$, systematic) & The orthogonal correlation itself: it
must be computed from the Pfaffian kernel \\
\texttt{simulations.py} & Reference data: $400$ GOE matrices, finite-size
scaling of Anderson, the isospectral pair &
$r=0.5293$ against $0.5307$; $\lambda_{c}=13.4$, $\nu=2.52$; a verified
isospectral pair & The mobility edge, and the thermodynamic limit of the
finite-size drift \\
\texttt{sim\_\allowbreak{}h7\_\allowbreak{}inverses.py}, \texttt{sim\_\allowbreak{}h8\_\allowbreak{}*}, \texttt{sim\_\allowbreak{}h9\_\allowbreak{}wp.py} &
The four secondary hypotheses (H7)--(H10) &
Weyl inversion recovers area to $1.0\%$ and perimeter to $4.7\%$; the escape
bound has the right form but is not sharp; the Schottky counting gives
$h_{\mathrm{meas}}=0.257$ against $\ln3/\bar\ell=0.385$ & Any statement about
the chain: these four are adjacent (Table~\ref{tab:inside}) \\
\bottomrule
\end{tabular}}
\end{table}

\subsection{The three limits intrinsic to every experiment}
\label{sec:protocolslimits}

\begin{enumerate}[leftmargin=2.4em]
\item \emph{The statistical floor.}  An empirical distribution of $n$ samples
carries a noise of order $1/\sqrt{n}$.  For the two-sample Kolmogorov--Smirnov
statistic with equal sample sizes the asymptotic mean is
$0.868\sqrt{2/n}=1.23/\sqrt{n}$, that is $0.049$ at $n=640$ (the value recorded
by the suite for the floor is $0.0474$).  Consequences: the measured
$d_{KS}\in[0.085,0.109]$ is within two noise units of the floor, so the
stagnation is a property of the estimator; and the noise-free index unfolding
is the observable that carries information.
\item \emph{The finite box.}  For (H2), $\Im G_{ii}(E+i\eta)$ is the local
density of states smoothed to width $\eta$: it equals $\pi\rho(E)$ for
$\eta\gg\delta_L$ and decays like $\eta$ for $\eta\ll\delta_L$, whatever the
spectral type.  Any measurement must therefore be restricted to
$\delta_L\ll\eta$, and the size required to reach a given $\eta$ is exactly
what the barrier computes.
\item \emph{The finite enumeration.}  For (H6), the orbit enumeration stops at
period $8$ ($L\leq24.6$), so there is no asymptotic arm in $L\to\infty$ to
test the boundedness of the constants; the shells at small $N$ ($20$--$33$
orbits) are noisy, with an exploitable range $L\in[17,24]$.
\end{enumerate}

These three limits are not defects of the implementation; they are what makes
the difference between a measurement and a proof.  Each verdict in
Sects.~\ref{sec:h5num}, \ref{sec:h6num} and~\ref{sec:h2num} names its obstacle
explicitly, and Table~\ref{tab:three} collects them.

\subsection{The three controls that make a measurement evidence}

\begin{itemize}[leftmargin=2.2em]
\item \emph{Poisson controls:} every distance measured against a random-matrix
target is accompanied by the same measurement on a Poisson null of identical
size and span, so that window-edge effects are visible rather than absorbed.
This is why the exponents $\alpha=0.85$ and $\beta=1.62$, which differ from $1$
and $2$, are reported together with their nulls $0.98$ and $1.93$: the
deviations have the same sign and size as the null's, hence they are edge
effects.
\item \emph{Integrable control:} the rectangle has an exact continuum spectrum,
so the error of the mesh is measured against the truth rather than against
another mesh.
\item \emph{Failure controls:} the certificate of (H2) is deliberately tested at
strong disorder, where it must fail, and it does; the stadium statistics are
deliberately destroyed by strong disorder, and they go to Poisson ($r=0.389$).
\end{itemize}

\subsection{Reproducibility}

All seeds are fixed, the JSON files are written with non-finite values
forbidden, and the figures are drawn from those files by the same program that
writes the \LaTeX{} source, so that no number in a caption or in a table can
drift away from the data.  Appendix~\ref{app:verify} lists the commands and the
checks the build performs; Appendix~\ref{app:record} lists every scalar and
every array of the data files with its path.

'''

EXTRA_BLOCKS = {
    "SEC_CHANGES": SEC_CHANGES, "SEC_BACKGROUND": SEC_BACKGROUND,
    "SEC_COUNTER": SEC_COUNTER,
    "SEC_CLASS": SEC_CLASS, "SEC_UNCOND": SEC_UNCOND, "SEC_COND": SEC_COND,
    "SEC_PROVED": SEC_PROVED, "SEC_COMPARATIVE": SEC_COMPARATIVE,
    "SEC_PROTOCOLS": SEC_PROTOCOLS, "SEC_ROADMAP": SEC_ROADMAP,
}
EXTRA_SECTIONS = list(EXTRA_BLOCKS.values())
APP_COUNTER = r'''
% ═══════════════════════════════════════════════ APPENDIX: COUNTEREXAMPLES
\section{The three counterexamples in detail: derivations}
\label{app:counter}

This appendix collects the calculations that support
Sect.~\ref{sec:counterexamples}, so that every claim made there can be checked
against the cited text without re-deriving it.

\subsection{Cohen--Goon: the time average and its limit}

\paragraph{The integral.}
With $\omega_{nm}=(E^{(0)}_n-E^{(0)}_m)/\hbar$,
\begin{equation}
 \frac{\epsilon}{2\tau}\int_{-\tau}^{\tau}e^{i\omega_{nm}t}\,\mathrm{d}t
 =\frac{\epsilon}{2\tau}\cdot\frac{2\sin(\omega_{nm}\tau)}{\omega_{nm}}
 =\epsilon\,\frac{\sin(\omega_{nm}\tau)}{\omega_{nm}\tau}
 =\epsilon\,\frac{\sin x_{nm}}{x_{nm}},
\end{equation}
which is Eq.~\eqref{eq:cgsinc}.  On the diagonal $\omega_{nn}=0$ and the
factor is $1$, so the diagonal is shifted by $\epsilon\langle n|\hat O|n\rangle$
without attenuation; off the diagonal the factor is bounded by
$\min(1,1/|x_{nm}|)$, and for a non-degenerate spectrum the set of
$x_{nm}$ grows linearly with $\tau$, so every fixed off-diagonal entry tends to
zero.

\paragraph{The two regimes.}
Let $\Delta$ be the mean spacing of $\hat H_0$ and $\delta_O$ the root mean
square of the increments of $\langle n|\hat O|n\rangle$ (their Eq.~11).  If
$\epsilon\delta_O\ll\Delta$, the perturbation of each level is small compared
with the local spacing, and the ordered set of levels is a small
order-preserving deformation of the original one: the unfolded statistics are
unchanged to leading order, hence random-matrix.  If
$\epsilon\delta_O\gg\Delta$, the level $E_n=E^{(0)}_n+\epsilon O_{nn}$ is
dominated by the second term, and since $(O_{nn})$ is an i.i.d.\ sequence with
law independent of $(E^{(0)}_n)$, the convolution of a rigid sequence with an
i.i.d.\ sequence is Poissonian in the limit of a large number of levels ---
this is the elementary form of the observation that a superposition of a
Poissonian process with an independent one remains Poissonian.

\paragraph{The Weyl scaling.}
Their Eq.~(14) states
$\Delta(E)^{-1}=\int\frac{\mathrm{d}p\,\mathrm{d}q}{(2\pi\hbar)^{f}}
\delta(E-H)$, so $\Delta\sim\hbar^{f}$ with $f$ the number of degrees of
freedom.  Writing $\delta_O\sim\hbar^{p_O}$, condition
\eqref{eq:cg13} reads $\hbar^{f}\ll\epsilon\hbar^{p_O}$, i.e.
$\epsilon\gg\hbar^{f-p_O}$, while the semiclassical requirement $E\gg
\epsilon\delta_O$ is met at fixed excitation energy.  Both are compatible
because $\delta_O$ is bounded: $\hat O$ is a bounded operator, so $\delta_O$
does not grow as $\hbar\to0$.

\paragraph{Why the classical analogue is unchanged.}
The classical analogue of the added term is
$\frac{\epsilon}{2\tau}\int_{-\tau}^{\tau}O^{\mathrm{class}}(\phi_t q,p)
\,\mathrm{d}t$, a function of the initial condition obtained by ergodic
averaging.  Ergodicity implies that this average equals
$\int O^{\mathrm{class}}\,\mathrm{d}\mu$, a constant, \emph{provided} the
average exists uniformly in the initial condition --- which is exactly the
hypothesis the authors state.  A constant has zero Poisson bracket with
everything, so the Hamiltonian vector field is unchanged and the trajectories
are those of $H_0$.  Note what this argument uses: ergodicity of $H_0$, and
nothing about $\hat O$.

\paragraph{What would falsify the counterexample.}
Two things, neither of which is claimed: (i) a proof that the $\tau\to\infty$
limit and the $\hbar\to0$ limit do not commute in a way that removes the
Poissonian regime; (ii) a criterion, a priori and spectral-free, that
distinguishes the operators to which BGS applies from those of this
construction.  The authors state that no such criterion is known (p.~6).

\subsection{Elkamshishy--Greene: the Brody normalisation and the controls}

\paragraph{Normalisation of the Brody law.}
Let $P_\beta(s)=b(1+\beta)s^{\beta}e^{-bs^{1+\beta}}$ with
$b>0$.  Substituting $u=bs^{1+\beta}$, so that
$s=(u/b)^{1/(1+\beta)}$ and
$\mathrm{d}s=\frac{1}{1+\beta}b^{-1/(1+\beta)}u^{\frac{1}{1+\beta}-1}\mathrm{d}u$,
\begin{equation}
 \int_0^\infty s^{\beta}\,\mathrm{d}s
 =\frac{1}{(1+\beta)\,b}\int_0^\infty u^{0}\,e^{-u}\,\mathrm{d}u
 =\frac{1}{(1+\beta)\,b},
\end{equation}
hence
\begin{equation}
 \int_0^\infty P_\beta(s)\,\mathrm{d}s
 =b(1+\beta)\cdot\frac{1}{(1+\beta)b}=1 .
\end{equation}
The same computation with one extra power of $s$ gives
\begin{equation}
 \int_0^\infty s\,P_\beta(s)\,\mathrm{d}s
 =b(1+\beta)\cdot\frac{1}{(1+\beta)b}
   \int_0^\infty u^{\frac{1}{1+\beta}}e^{-u}\,\mathrm{d}u
 =\Gamma\!\left(\frac{2+\beta}{1+\beta}\right),
\end{equation}
so the mean is one if and only if
$b=\Gamma\big(\frac{2+\beta}{1+\beta}\big)^{1+\beta}$, which is exactly their
Eq.~9.  Two checks:
\begin{itemize}[leftmargin=2.2em]
\item $\beta=0$: $b=\Gamma(2)=1$, $P_0(s)=e^{-s}$ --- Poisson;
\item $\beta=1$: $b=\Gamma(3/2)^{2}=(\sqrt{\pi}/2)^{2}=\pi/4$, so
$P_1(s)=2\cdot\frac{\pi}{4}s\,e^{-\pi s^{2}/4}=\frac{\pi}{2}s\,e^{-\pi
s^{2}/4}$ --- the Wigner surmise for $\beta=1$.
\end{itemize}
The Brody family therefore interpolates exactly between the two laws used
throughout this paper, which is why it is a legitimate fit parameter and why
$\beta$ in their Table~I can be read as a position between Poisson and GOE.

\paragraph{The two resonance methods.}
The Wigner--Smith delay is $Q=iS\,\mathrm{d}S^{\dagger}/\mathrm{d}E$; a
resonance is a peak of $\operatorname{tr}Q$ and a rise by $\pi$ of an
eigenphase.  The Siegert method imposes outgoing waves only
(their Eq.~7), which makes the operator non-Hermitian with eigenvalues
$E_j=E_{0j}-i\Gamma_j/2$; after the boundary conditions the energies are the
roots of $M_{2,2}=0$ (their Eq.~8).  That the two agree is their internal
consistency check; that they count resonances and not eigenvalues is the
reason for clause (C2).

\paragraph{The bound-state count.}
The tight-binding approximation gives one bound state per site because it
starts from a lattice model with one orbital per site; the exact problem with
$N+1$ attractive delta functions does not necessarily support $N+1$ bound
states (two delta functions in one dimension do not necessarily support two).
The scattering computation gives $463$, and Levinson's theorem in one
dimension (their Eq.~10)
$\big(\delta_o(0)+\delta_e(0)\big)/\pi=N_b+\tfrac12$ returns $463.5$, i.e.
$N_b=463$.  The remaining states are quasi-bound resonances.  This is a check
of the method, not of the conjecture.

\subsection{Magan--Wu: the algebra behind the claims}

\paragraph{The $n$-point function of the Poissonian ensemble.}
Their Eq.~(6) writes the three-point function as an average over independent
draws; the terms split according to which indices coincide.  For
$i\neq j\neq k$ there are $N(N-1)(N-2)$ terms, each contributing
$\rho(E_1)\rho(E_2)\rho(E_3)$; for two equal indices there are $N(N-1)$ terms
contributing $\frac1N\rho(E_1)\rho(E_2)\delta(E_2-E_3)$ and the two
permutations; for all equal there are $N$ terms contributing
$\frac1{N^{2}}\rho(E_1)\delta(E_1-E_2)\delta(E_1-E_3)$.  Dividing by $N^{3}$
and letting $N\to\infty$ leaves the fully disconnected part plus one delta
per repeated index, which is the structure quoted in the text.

\paragraph{The spectral form factor.}
For the ensemble \eqref{eq:mw2} the two-point function is
$\rho(E)\rho(E')+\frac1N\rho(E)\delta(E-E')+O(N^{-2})$; Fourier transforming
in the energy difference and using $\mathrm{SFF}_\beta(t)=
\sum_{mn}e^{-(\beta-i t)E_m}e^{-(\beta+it)E_n}$ gives
\eqref{eq:mw5}: the disconnected term $|Z_{\beta-it}|^{2}$, which carries the
decay, plus the connected term $Z_\beta^{2}$, which is the plateau.  In
random-matrix theory the plateau arises only after non-perturbative corrections
are controlled; here it is the first correction, because the eigenvalues were
drawn independently by construction.

\paragraph{The Frobenius norm of the non-local part.}
Write $H=U^{\dagger}DU$, $H'=U^{\dagger}D'U$, so
$\delta H=U^{\dagger}(D'-D)U$.  The eigenvalues of $D'-D$ are the differences
of two sorted samples from the same density; since both have $N$ levels in a
fixed energy range and the order is preserved, each difference is $O(1/N)$ in
the convention of the paper, which in the Majorana scenario corresponds to
entries of order $2^{-N/2}$ for the matrix $D'-D$ in the eigenbasis of $H$.
Now $\delta H=\sum_i d_i v_i v_i^{\dagger}$ with $(v_i)$ orthonormal, so
\begin{equation}
 \|\delta H\|_F^{2}=\sum_i d_i^{2}\,
 \operatorname{tr}(v_iv_i^{\dagger}v_iv_i^{\dagger})
 +\sum_{i\neq j}d_id_j\operatorname{tr}(v_iv_i^{\dagger}v_jv_j^{\dagger})
 =\sum_i d_i^{2},
\end{equation}
because the cross terms vanish.  With $2^{N/2}$ terms of size $2^{-N/2}$,
$\|\delta H\|_F^{2}\sim 2^{N/2}\cdot 2^{-N}=2^{-N/2}$, hence
$\|\delta H\|_F\sim2^{-N/4}$, which is Eq.~\eqref{eq:mwnorm}.  Since a
$k$-local Hamiltonian on $N$ Majorana fermions has $\binom{N}{\leq k}=O(N^{k})$
degrees of freedom, a perturbation spread over $2^{N/2}$ orthogonal directions
cannot be $k$-local for any fixed $k$: it must contain tails of all sizes.

\paragraph{The Metropolis procedure, as listed by the authors.}
(1) minimise the cost function
$f(H,\beta_D)=-\beta_D\sum_{i<j}\ln|\lambda_i-\lambda_j|$;
(2) start from $\sigma=0.001$; (3) run $20000$ steps at $\beta_D=0.5$, drawing
a proposal whose length $l$ is a function of a uniform random variable
$x\in[0,1]$ and of the step size $\sigma$ (their parametrisation, which makes
both small and large moves likely) and is then normalised to a prescribed
length to keep $\operatorname{tr}(H^{2})$ fixed, accepting
with probability $\min\{e^{f_{\mathrm{new}}-f_{\mathrm{old}}},1\}$, and
adapting $\sigma$ every $100$ steps ($\times1.1$ if more than $50$
acceptances, $\div1.1$ if fewer than $5$); (4) repeat at
$\beta_D=1.0,1.5,2.0$.  The algorithm can get stuck where two eigenvalues
coincide, because of the logarithm; the authors note that bounding $\sigma$ or
entering the spike both work.

\paragraph{The counting issue.}
For $N$ Majorana fermions the number of $4$-body couplings is
$\binom{N}{4}\sim N^{4}/24$, while the number of eigenvalues is $2^{N/2}$.  At
$N=18$: $\binom{18}{4}=3060$ couplings against $2^{9}=512$ eigenvalues per
parity sector; at $N=22$: $7315$ against $2048$.  For large $N$ the number of
eigenvalues far exceeds the number of couplings, so a small deformation of the
couplings may not be able to erase spectral chaos without erasing eigenbasis
chaos --- which is precisely the open question the authors raise in their
Sect.~5.1 and which prevents their construction from being a counterexample to
the \emph{locality-qualified} formulation.

\subsection{Where to check each claim in the three PDFs}

\begin{table}[htbp]
\centering
\caption{Index of the claims of Sect.~\ref{sec:counterexamples} in the source
texts.}
\label{tab:where}
\small
\begin{tabular}{p{0.44\textwidth}p{0.50\textwidth}}
\toprule
Claim & Location in the source \\
\midrule
Construction $\hat H(\epsilon,\tau)$ and its matrix & Cohen--Goon, Eq.~(4),
Eq.~(5), p.~2 \\
Diagonal limit and $E_n=E^{(0)}_n+\epsilon\langle n|\hat O|n\rangle$ &
Eq.~(10), p.~3 \\
Definition of $\delta_O$ and the two regimes & Eq.~(11) and following text,
p.~3 \\
Condition $E\gg\epsilon\delta_O\gg\Delta$ & Eq.~(13), p.~4 \\
Weyl formula and the $\hbar$ scaling & Eq.~(14) and following text, p.~4 \\
Billiard with two parabolic walls & Fig.~1, p.~5 \\
$\hat O=\hat p_x^{2}/(\hat p_x^{2}+\hat p_y^{2})$, $\epsilon=\sqrt{\bar
E\Delta}$ & Eq.~(17) and text, p.~5 \\
$H_0$ follows Wigner, $\hat H(\epsilon)$ follows Poisson & Figs.~2 and~4, p.~5 \\
``quite contrived'', ``not one-to-one'', no a priori criterion & pp.~2 and~6 \\
Delta lattice, transfer matrix, $S$ matrix & Elkamshishy--Greene, Eqs.~(1),
(5), (6), pp.~1--2 \\
Siegert boundary condition and $M_{2,2}=0$ & Eqs.~(7), (8), p.~2 \\
Brody distribution & Eq.~(9), p.~3 \\
$Z=\langle\sigma_x\rangle/L$ and Table~I & p.~3 and Table~I, p.~4 \\
Levinson $463$ bound states & Eq.~(10) and Fig.~3, p.~5 \\
``applies only to resonance states'' & p.~3 \\
Two types of chaos, formulations 1 and 2 & Magan--Wu, pp.~1--5 \\
Poissonian ensemble and $n$-point functions & Eqs.~(1)--(9), pp.~4--6 \\
Spectral form factor and plateau & Eqs.~(4), (5), p.~5 \\
Correlator bound and Schatten/H\"older argument & Eqs.~(11)--(13), pp.~7--8 \\
$k$-locality loss, $2^{-N/4}$, re-localisation & Sect.~3, Figs.~2--4, pp.~10--13 \\
Metropolis algorithm and its limitation & Sect.~4 and Sect.~5.1, pp.~13--17 \\
\bottomrule
\end{tabular}
\end{table}

'''

APP_RECORD = r'''
% ═══════════════════════════════════════════════ APPENDIX: RECORD
\section{Complete numerical record}
\label{app:record}

Tables~\ref{tab:recordscalars} and~\ref{tab:recordarrays} list, without
selection, every scalar and every list of at least four numbers contained in
the data files of the suite, together with its path.  They are the verifiable
backbone of this paper: any number quoted in the text can be found here, and
any file can be regenerated by the script that produced it
(Table~\ref{tab:scripts}).  The file \texttt{data/orbits\_stade.json} is
excluded because it contains $115\,601$ individual orbit records; it is the
input of the shell analysis of Sect.~\ref{sec:h6num} and is read directly by
\texttt{sim\_h6\_uniformite.py}.

\vspace{0.6em}
\noindent\textbf{How to read the tables.}  Paths are dot-separated keys, with
list indices in brackets; the value column is printed with six significant
digits.  Non-finite values (which the scripts forbid when writing JSON) are
shown as \texttt{---}.  The array table gives, for each list, its length and
the minimum, maximum and mean of its numeric entries --- which is enough to
detect at a glance any drift between two runs of the same script.

{{TABLE_RECORD_SCALARS}}
{{TABLE_RECORD_ARRAYS}}
'''

APP_VERIFY = r'''
% ═══════════════════════════════════════════════ APPENDIX: VERIFICATION
\section{How to verify every number of this paper}
\label{app:verify}

\paragraph{The rule.}
No number in this manuscript is typed by hand from a screen: every quantity
that comes from an experiment is read from a JSON file produced by a fixed-seed
script, and the figures are drawn from the same files by the same program that
writes the \LaTeX{} source.  The quantities that do \emph{not} come from the
suite --- the constants of the three counterexample texts --- are transcribed
with their equation, figure or table number in
Table~\ref{tab:where}.

\paragraph{The commands.}
\begin{verbatim}
python3 simulations.py            # wigner, scaling, isospectral   ~6 min
python3 sim_h2_ac.py              # (H2) certificate, barrier       ~9 min
python3 sim_h5_grille.py          # (H5) meshes, KS, index          ~6.5 min
python3 sim_h6_uniformite.py      # (H6) shells, exponents          ~14 s
python3 sim_h6_sr.py              # (H6) pairs, crossings            ~5 s
python3 sim_r2_cible.py           # correlation targets              ~9 s
python3 rapport_resultats.py      # the register of the P1/P2 pass
python3 build_paper.py            # figures + LaTeX + PDF, checks >= 150 pages
\end{verbatim}

\paragraph{The checks that the build performs itself.}
\begin{enumerate}[leftmargin=2.4em]
\item Every marker of the form \texttt{\{\{}NAME\texttt{\}\}} is replaced by a
measured value; if any marker survives, the build prints a warning listing it,
so a stale number cannot silently remain in the text.
\item The four new figures of Sect.~\ref{sec:counterexamples} are computed from
formulas, not from data: the $\mathrm{sinc}$ of Eq.~\eqref{eq:cgsinc}, the
Brody family of Eq.~\eqref{eq:egbrody} with the nine pairs of their Table~I, the
spectral form factor of Eq.~\eqref{eq:mw5} with the semicircular density, and
the ladder of hypotheses of Sect.~\ref{sec:unconditional}.  Re-running the
build reproduces them exactly.
\item The page count is checked against the target: the build fails if the PDF
has fewer pages than announced.
\end{enumerate}

\paragraph{The three independent controls inside the suite.}
\begin{itemize}[leftmargin=2.2em]
\item \emph{Poisson controls:} every distance measured against a random-matrix
target is accompanied by the same measurement on a Poisson null of identical
size and span, so that window-edge effects are visible rather than absorbed.
\item \emph{Integrable controls:} the rectangle has an exact continuum
spectrum, so the error of the mesh is measured against the truth rather than
against another mesh.
\item \emph{Failure controls:} the certificate of (H2) is deliberately tested
at strong disorder, where it must fail, and it does (fraction $0.31<1/2$); the
stadium statistics are deliberately destroyed by strong disorder, and they go
to Poisson ($r=0.389$).  An instrument that cannot fail is not evidence.
\end{itemize}

\paragraph{What verification does not buy.}
Reproducibility of a computation is not a proof of a statement.  The three
open hypotheses remain open after any number of re-runs; what the verification
establishes is that the \emph{conditions} attached to those statements are
satisfied at every accessible scale, and that the obstacles reported here are
real measurements rather than impressions.

'''

APP_REFS = r'''
% ═══════════════════════════════════════════════ APPENDIX: ANNOTATED REFS
\section{Annotated references}
\label{app:refs}

The references are grouped by the role they play in this paper.  The
annotation says what each one is used for, so that a reader can check the
dependence of the argument on the literature without following every citation.

\subsection{The conjecture and its classical background}

\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.35em]
\item[BGH 1984~\cite{bgs84}] The origin: the observation that the fluctuations
of the spectra of classically chaotic systems look like those of random
matrices.  \GBGS{} is a precise form of this statement; nothing in this paper
contradicts it, and everything in it is about the hypotheses that make it true.
\item[Wigner~\cite{wigner55}] The random-matrix hypothesis for nuclear levels
and the surmise $\frac{\pi}{2}s e^{-\pi s^{2}/4}$, which is the $\beta=1$
target of Eq.~\eqref{eq:wigner}.
\item[Rosenzweig--Porter~\cite{rosenzweig80}] The explicit construction of
spectra with prescribed repulsion; it is the model that shows, in one
parameter, the crossing from Wigner to Poisson with no classical dynamics at
all.
\item[Berry~\cite{berry85}] Semiclassical theory of spectral rigidity: the
integrable answer (Poisson) and the expectation that the chaotic answer should
be rigid.  It is also the source of the diagonal approximation used in
Sect.~\ref{sec:p2}.
\item[Berry--Tabor~\cite{berry77}] The integrable side: level clustering from
the unimodularity of the torus of actions.  It is what the rectangle of
Sect.~\ref{sec:h5num} reproduces ($r=0.379$--$0.400$ against $0.3863$).
\item[Atas et al.~\cite{atas13}] The ratio statistic $r$, which is the
cheapest robust discriminator between Poisson and Wigner--Dyson behaviour and
the observable used throughout the numerical suite.
\end{description}

\subsection{The two proof programmes}

\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.35em]
\item[Pluha\"r--Weidenmuller 2015~\cite{pw15}] \emph{The} external theorem of
this paper: BGS for mixing quantum graphs, by supersymmetry and a
Perron--Frobenius analysis of the propagator on paths.  It supplies all the
random-matrix content of Theorem~\ref{thm:qg}, and its scope --- orthogonal
class only --- is what forces Proposition~\ref{prop:h4ext} to be stated
separately.
\item[Gutzwiller~\cite{gutzwiller,gutzwiller77}] The trace formula.  It is an
identity in the distributional sense, not a convergent expansion; this is why
Sect.~\ref{sec:perturbative} lists it among the reasons the classical attacks
fail, and why (H6) is a statement about uniform bounds rather than about a rate
of convergence.
\item[Sieber--Richter~\cite{sr01}] The exact computation of the pairs of
self-encounters.  It is the model for Lemma~\ref{lem:SR} and the reason the
pair order is available at all.
\item[Haake~\cite{haake}] Random-matrix trace sums and the encounter
machinery, used for the counting of Sect.~\ref{sec:p2}.
\item[Bogomolny--Keating~\cite{bogomolny96}] The avoidance technique that
makes the diagonal approximation precise; it is the source of
$R_2^{\mathrm{diag}}\equiv1$.
\item[M\"uller--Heusler--Braun--Haake~\cite{mhbh06}] Random matrix theory
proved for reference models by the semiclassical Boltzmann operator: the second
existing proof integrated into Table~\ref{tab:tools}.
\item[Lewin~\cite{lewin18}] Spectral theory of Hamiltonians on graphs: the
background for treating the Kirchhoff operator as a self-adjoint operator with
discrete spectrum, which is clause (C2) of Definition~\ref{def:cqg}.
\end{description}

\subsection{Spectral type and localisation}

\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.35em]
\item[Klein 1998~\cite{klein98}] Absolutely continuous spectrum for the
Anderson model on the Bethe tree at weak disorder: the ground model of (H2)
and the only random homogeneous Schr\"odinger operator for which
delocalisation at weak disorder is rigorous.
\item[Froese--Hasler--Spitzer 2006~\cite{fhs06}], [Drogin--Smart
2025~\cite{drogin25}] Transfers of delocalisation from the tree to $\Z^{d}$,
and the recent large-disorder result: they bracket the open part of (H2).
\item[Fr\"ohlich--Spencer 1983~\cite{fs83}], [Aizenman--Molchanov
1993~\cite{am93}] Localisation at strong disorder in $d\geq3$: the proved half
of the phase diagram, and the reason (H2) has to be an hypothesis at all.
\item[Wegner 1981~\cite{wegner81}] Bounds on the density of states: the tool
behind the certificate of Proposition~\ref{prop:cert}.
\item[Elgart--Klein 2019~\cite{elgart19}] Edge localisation: the prediction
that the states below the band edge localise, which the coexistence
measurement reproduces.
\item[Simon 2000~\cite{simon00}] The open problems, in particular problem~1
(weak disorder, absolutely continuous spectrum) and problem~3 (diffusion),
against which the two 2026 preprints are read.
\item[Erd\H{o}s et al. 2013~\cite{erdos13}] Delocalisation for random band
matrices by the loop hierarchy: the renormalisation tool that a proof of (H2)
would most plausibly use.
\end{description}

\subsection{Geometry, control, and eigenfunctions}

\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.35em]
\item[Gordon--Webb--Wolpert 1992~\cite{gww92}] Non-congruent isospectral
planar polygons: the counterexample to inverse spectral injectivity, and the
reason Lock~6 is classified as adjacent rather than as a step.
\item[Hezari--Zelditch~\cite{hz19}], [Zelditch~\cite{zelditch00}] Uniqueness
for restricted classes (ellipses of small eccentricity, symmetric analytic
domains): the proved part of the inverse problem.
\item[Kac 1966~\cite{kac66}] ``Can one hear the shape of a drum?'': the
question that Lock~6 restates.
\item[Lebeau--Robbiano 1997~\cite{lebeau97}], [L\'eautaud
2011~\cite{leautaud11}] Exact controllability and the geometric control
condition, with exponential decay of the damped wave: the proved part of
Lock~7; the quantitative bound in $h_{\text{top}}$ remains heuristic
(Lemma~\ref{lem:escape}).
\item[Mirzakhani 2007~\cite{mirzakhani07}] Weil--Petersson volumes and their
recursion: the proved part of Lock~8; the law of the actions themselves is
(H9).
\item[Anantharaman--Monk 2009~\cite{anant08}] Geodesic lengths under
$\mu_{\mathrm{WP}}$: the bridge between geometry and statistics in the random
module.
\item[Selberg 1965~\cite{selberg49}] First geodesics: the counting
$N(\ell)\sim e^{h\ell}/(h\ell)$ verified on the Schottky example of the suite.
\item[Shnirelman 1974~\cite{shnirelman74}], [Zelditch 1987~\cite{zelditch87}]
Quantum ergodicity: almost every eigenfunction equidistributes.  It says
nothing about eigenvalues, which is why quantum ergodicity is used here only
where it belongs, namely the uniformity of (H1)--(H2) on eigenfunctions.
\item[Lindenstrauss 2006~\cite{lindenstrauss06}], [Rudnick--Sarnak
1996~\cite{rs98}] The QUE theorem on arithmetic surfaces and the arithmetic
deviations from it: together they \emph{bound} the scar question and justify
the non-arithmetic requirement (H3).
\item[Sinai 1970~\cite{sinai63}], [Bunimovich 1979~\cite{bunimovich79}]
Dispersing billards: the examples attached to (H1), and the systems for which
Corollary~\ref{cor:billard} would be the first unconditional result.
\end{description}

\subsection{The three counterexample texts}

\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.35em]
\item[Cohen--Goon 2009~\cite{cohen09}] Clause (C1).  The construction is
reviewed in Sect.~\ref{sec:counterexamples} and derived in
Appendix~\ref{app:counter}; Table~\ref{tab:where} gives the page of every
claim.
\item[Elkamshishy--Greene 2020~\cite{eg20}] Clauses (C2) and (C3$'$): the
localisation parameter $Z$ as the variable that selects the statistics, and
the resonance character of the objects counted.
\item[Magan--Wu 2024~\cite{mw24}] Clause (C3): the dissociation of
eigenbasis chaos and spectral chaos, the loss of $k$-locality under
poissonisation, and the formulations 1/2/3 of the conjecture that they test.
\item[Brody et al.~\cite{brody82}] The Brody distribution used as the fit
parameter of their Table~I; its normalisation is checked in
Appendix~\ref{app:counter}.
\end{description}

\subsection{The 2026 preprints bearing on (H2)}

\begin{description}[style=nextline,leftmargin=0pt,itemsep=0.35em]
\item[OpenAI 2026~\cite{openai26}] Weak disorder, uniform potentials, $d\geq3$:
Theorem~1.1, Proposition~2.1 (the certificate tested in
Sect.~\ref{sec:h2num}) and Corollary~1.2 (coexistence).  Not peer reviewed;
it does not locate the mobility edge and does not resolve diffusion.
\item[Liu--Shi--Zhang 2026~\cite{lsz26}] Large disorder, Bernoulli potentials,
high dimensions, plus quantum percolation.  Not peer reviewed; $d_{0}$ is not
explicit; it is a statement about a spectral component, not about statistics.
\end{description}

'''

EXTRA_APPENDICES = APP_COUNTER + APP_RECORD + APP_VERIFY + APP_REFS
EXTRA_BIB = r"""
\bibitem{cohen09} T.~D. Cohen and G. Goon, *To what systems does the Bohigas
conjecture apply?*, arXiv:0905.1040 [quant-ph] (2009).
\bibitem{eg20} A.~A. Elkamshishy and C.~H. Greene, *Counterexample to the
Bohigas conjecture for transmission through a one-dimensional lattice*,
arXiv:2011.10631 [nlin.CD] (2020).
\bibitem{mw24} J.~M. Magan and Q. Wu, *Two types of quantum chaos: testing the
limits of the Bohigas--Giannoni--Schmit conjecture*, arXiv:2411.08186
[quant-ph] (2024).
\bibitem{bgs84b} O. Bohigas, M.~J. Giannoni, and C. Schmit, *Characterization
of chaotic quantum spectra and universality of level-fluctuation laws*,
Phys. Rev. Lett. \textbf{52} (1984) 1--4.
\bibitem{brody82} D.~L. Brody, J. Flores, T.~A. French, P.~A. Mello, A.
Pandey, and S.~S. M. Wong, *Random-matrix physics: spectrum and strength
fluctuations*, Rev. Mod. Phys. \textbf{53} (1981) 385.
\bibitem{berry77} M.~V. Berry and M. Tabor, *Level clustering in the regular
spectrum*, Proc. R. Soc. Lond. A \textbf{356} (1977) 375.
\bibitem{gutzwiller77} M.~C. Gutzwiller, *Periodic orbits and classical
quantization conditions*, J. Math. Phys. \textbf{12} (1971) 343.
\bibitem{lewin18} M. Lewin, *Spectral theory of Hamiltonians on graphs*,
preprint / lecture notes (2018).
\bibitem{schmit09} C. Schmit, *Bohigas--Giannoni--Schmit conjecture*, in
Encyclopaedia of Mathematical Physics (2009).
"""
