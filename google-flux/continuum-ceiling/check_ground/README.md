# A shorter all-time check

Run `python ground.py` with the Python standard library. The rational check gives a probability below **94.158 parts per million** for the notebook-angle interval. The tighter spectral result is proved in the [main calculation](../).

Label each of the 64 closed-flux configurations by the six plaquettes whose boundaries are present modulo two. Up to an additive constant the Hamiltonian is $H=D-X$, where $D$ has diagonal entries $14L/5$ for occupied length $L$ and $X$ flips one of six plaquettes. The empty configuration has diagonal value zero. Every nonempty one has at least four occupied links. The operator norm of $X$ is 6, so Weyl's inequality gives a second eigenvalue of at least $56/5-6=26/5$. The empty configuration gives a ground energy of at most zero.

The 64 integers in `trial.json` specify an approximate ground vector $v$ after normalization. Their generation method has no bearing on the proof. The program recomputes its Rayleigh quotient $E$ and residual. For the true ground vector $g$, the sine of its angle from $v$ is at most $e=\|(H-E)v\|/(26/5-E)$. The norm of the difference between their rank-one projectors is at most $e$. After choosing the sign of $g$, the distance between the two vectors is at most $\sqrt{2}e$.

Let $P$ select the link configurations connecting the marked sites and let $u$ be the initial WALA state. The ground and excited parts of $u$ keep their norms for all continuous times. Consequently the projected amplitude is at most

$$
\|Pv\| + \sqrt{1-|\langle u,v\rangle|^2} + (1+\sqrt{2})e .
$$

For $r=\tan(\theta/2)$ the WALA amplitude of a face word of weight $k$ is $r^k/(1+r^2)^3$. These amplitudes are rational at a rational center $r_0$. To cover $|r-r_0|\le d$, the program adds $\sqrt{6}d$ to the amplitude bound before squaring. This follows by differentiating the six normalized single-face factors. Both inequalities and the square roots used for the probability ceiling round outwards.
