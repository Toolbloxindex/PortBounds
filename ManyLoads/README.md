# ManyLoads

**Can one fitted circuit pass when you change the load?** A designer may have several terminations, overlapping frequency bands, and a different return-loss limit for each. Even perfect compliance at every measured frequency can leave this question open.

- With **one terminated port** and one observation side, one jointly feasible matrix per sample suffices for existence of some stable rational passive fit. The same choice at a given sample must work for all applicable loads. The [construction and degree bound](THEOREM.md) allow slow decay and high order.
- With **two terminated ports**, six ordinary diagonal loads can pass the entire table but fail to admit *any* such fit. A [weighted sum of six derivative conditions](review/OBSTRUCTION.md) certifies the impossibility. The same issue can arise observing both ends of a two-port.
- For a fixed collection of external ports and any number of terminated ports, [Theorems 2 and 3](THEOREM.md) give the missing local test, including the role of perfectly reflecting constant channels. See also the [separate proof check](review/TANGENCY.md).

All these claims concern upper limits, strictly contractive constant loads, fixed role assignments and finitely many closed bands. Between samples, behavior outside the limits you impose can be arbitrary. The [simple model comparison](../FieldFit/viewer.html) illustrates why a passing fit cannot validate unmeasured hardware.

## Run the exact checks

From the repository root, use a Python 3.11 or later interpreter with assertions enabled. All four programs use only the standard library.

~~~sh
python -B -S ManyLoads/check.py --check
python -B -S ManyLoads/review/verify.py
python -B -S ManyLoads/review/sharp.py
python -B -S ManyLoads/review/obstructions.py
~~~

The first command reconstructs 128 synthetic rational networks. Every undamped core violates at least one test. Every selected attenuated model meets all three load limits and passivity on the full imaginary axis. The degree of the common denominator reaches 40. Exactly 64 cases have a lossless contact at the internal port. The checker reduces the claims to polynomial signs in squared frequency and checks 12,395 subintervals with integer arithmetic. Run `python -B -S ManyLoads/check.py --case 0` to print the actual coefficients of a model. The output lists the numerators for ports 11, 12 and 22 followed by the common denominator, constant term first. The same numerator serves port 21.

These profiles are generated arithmetic tests. The proof covers other data. The [independent example](review/REVIEW.md) is a particularly useful control. The two loaded masks already hold at attenuation parameter 10, but the model fails passivity in a small frequency interval. The exact joint threshold is the square root of 102 **for that core**. It is not a universal tuning rule or a minimum engineering order.

## What to check first

1. At a sampled failure, first determine whether *any* passive reciprocal matrix within tolerance meets the masks. The [single-frequency solver](../disks/RF_FEEDBACK.md) can test one scalar load at a time. Any certified exclusion is decisive. Separate passes with different matrices cannot certify a simultaneous fit.
2. If a simultaneous solution exists and the first theorem applies, the sample conditions are compatible with unrestricted modeling. Add physical constraints, order limits and out-of-sample validation to answer a design question.
3. For several terminated ports, compute the active first-derivative constraints before investing in optimization across frequency.

The [review](review/REVIEW.md) records related work and limitations. The mathematical checks and examples use no vendor records.
