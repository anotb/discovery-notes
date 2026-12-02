# A charging waveform for an unknown cooling rate

Write time in units of the charge deadline and current in units of the required average. For the scalar model

\[
T_\lambda(t)=\int_0^t e^{-\lambda(t-s)}I(s)^2\,ds,
\]

the comparison is against the best nonnegative unit-charge waveform allowed to know the value of \(\lambda\). Its minimum peak \(H_*(\lambda)\) equals \(\lambda/(e^\lambda-1)\) up to \(\log 2\), and \(\lambda/(\lambda+1-\log 2)^2\) thereafter. The scripts include zero cooling by continuity. These are ambient-start, constant-resistance results for one thermal time constant.

The [1,024-stage waveform](witness1024.json) stays within a factor of **1.103062856** of this comparator for every rate and every time. Each integer in the file gives a relative current on an equal-duration interval. Multiply it by the stage count and divide by the sum of the integers to obtain the normalized current. The simpler smooth profile \(I(t)=1.05-0.04t-0.09t^2\) has factor below **1.103756**. Constant current reaches **1.157149**.

## Construction

For stage duration \(1/n\), propagation of the normalized temperature \(y=T_\lambda/H_*\) is

\[
y_{k+1}=e^{-\lambda/n}y_k+
\frac{1-e^{-\lambda/n}}{\lambda H_*(\lambda)}I_k^2.
\]

Starting at zero, impose a provisional peak of one and choose the largest current that keeps the new temperature below one for each sampled rate. After the last interval, scale all currents by their mean and round to integer weights. This produces a candidate. The upper certificate checks the stored integers directly and does not rely on greedy optimality or on the sampled rates.

```sh
python certify.py
python examples.py
# Optional reconstruction (NumPy):
python construct.py 1024 regenerated.json
```

## Certificate

1. For fixed rate the temperature is monotone during each constant-current stage, so its peak occurs at an endpoint. The script bounds endpoint values by propagating \(\lambda T\) with exact integer upper bounds and outward-rounded exponential factors. The temperature for any later stage of a decreasing schedule cannot exceed the larger of the existing peak and the largest remaining power.
2. For each fixed endpoint, \(T_\lambda\) is a positive Laplace integral, so its logarithm is convex in \(\lambda\) by Hölder's inequality. For \(0<\lambda<\log2\), \((\log H_*)''=-1/\lambda^2+1/(4\sinh^2(\lambda/2))\le0\). Above the breakpoint it equals \(-1/\lambda^2+2/(\lambda+1-\log2)^2\le1/\lambda^2\). The first derivatives match at the breakpoint.
3. On \([x,y]\), \(x>0\), the secant of \(\log H_*\) lies at most \((y-x)^2/(8x^2)\) above the function. Combining the two secant inequalities proves that the largest ratio anywhere in the interval is at most the larger endpoint ratio times \(\exp((y-x)^2/(8x^2))\). For \([0,1/2]\) concavity of \(\log H_*\) makes the factor one.
4. From \(1/2\) to \(2^{14}\) divide each octave into 1,024 equal subintervals. All evaluation points are exact dyadic rationals. Beyond \(2^{14}\), \(\lambda T\le\max I^2\) and \(1/(\lambda H_*)\) decreases to one. The endpoint-grid upper is 1.103062724 and the infinite tail upper is 1.103055251, rounded up.
5. For the smooth example, the decreasing quadratic is bounded above by its left-endpoint staircase on 4,096 equal cells. Squaring and applying the positive kernel preserves this ordering. The quadratic integrates to one exactly; its majorant is evaluated at its actual, slightly higher charge.

Python's Decimal exponentials and logarithms round to nearest at 80 decimal places of precision. Taking the next representable values on either side encloses their mathematical values. Temperature recurrences use exact integers on a \(10^{-24}\) grid and round outward. No third-party packages are needed for either certificate.
