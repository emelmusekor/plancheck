# Protocol: a revised plan for "two groups exist, and membership is related to the covariate"

Written on 26 December 2026, before the program of the revised plan (`examples/mixture_direct_effects.py`) was written. All data are simulated.
Drafted by an AI assistant (Claude) under the direction of DoYong Kim.

## 1. What is already known
All results of `criteria/protocol_mixture_regression_2026-12-26.md` for rules 1 and 2 at N = 300, and added runs at N = 600 and 1,200 with direct
effects of 0 and 0.2, are known (`results/mixture_regression`). Rule 2 fails with three classes at N = 300 (.57 to .72) and with classes that are
unrelated to z when z has direct effects (up to .18 at N = 300, .27 at N = 600, .45 at N = 1,200). The revision was chosen because of these results
and of a review of a draft of the article. No result of the revised plan has been seen.

## 2. The revised plan (rule 3)
The mixture model includes the direct effects of z. In class k the four indicators are normal with mean a_k + b_k z and an unrestricted covariance
matrix, and the probability of class k depends on z by a multinomial logistic model. All parameters are estimated together by maximum likelihood.
- BIC chooses among one to four classes. A model with k classes has 18 k + 2 (k - 1) parameters.
- If two classes are chosen, the relation of membership to z is tested by a likelihood-ratio test against the model in which the class
  probabilities do not depend on z (1 df). The level is .025, because a test at .05 could never be clearly below a limit of .05.
- Endings: one class; two classes, related to z (target); two classes, not related; three or more classes; failed fit.

## 3. Populations, criteria, and runs
The four scenarios, the generating values, and the criteria are those of the earlier protocol (at least .80 where the conclusion is true, at most .05
in every false scenario, undetermined within two Monte Carlo standard errors). N = 300, 600, and 1,200; direct effects 0, 0.2, and 0.4;
R = 1,000 per cell; seed 20270102 for every cell. All nine combinations of N and direct effect are reported.

## 4. Check of the code
- One class: the log likelihood equals that of a multivariate regression computed with least squares (difference below 1e-6).
- Two classes: on 12 data sets (three per scenario, N = 300, direct effect 0.2, seed 2), the log likelihood of the solution is recomputed with
  scipy.stats, and a general optimizer (BFGS on all parameters) is started from the solution. The program passes if the recomputed value agrees
  within 1e-6 and the optimizer does not improve the log likelihood by more than 0.01 in any data set, for the model with and without the
  relation to z.
- One data set of N = 20,000 with two related classes and a direct effect of 0.2: the estimated class means, direct effects, and logistic slope lie
  within 0.1 of the generating values.
If the program does not pass, it is corrected before the main run, and the correction is reported.

## 5. Expected results
- No classes: near 0 at every N.
- Classes unrelated to z: about .025 at N = 600 and 1,200 for every direct effect, because the model is correct; possibly somewhat more at N = 300,
  because the test relies on a large-sample approximation.
- Three classes: too often at N = 300; how fast the rate falls with N is not predicted. The model has more parameters per class than that of rule 2,
  so BIC may need more data to find the third class.
- Conclusion true: at least .80 at N = 600 and 1,200; lower than rule 2 at N = 300 for the same reason.
- It is not known whether the revised plan meets all criteria at N = 600. It is expected to do so at N = 1,200.

Everything added after the results are known will be labeled as added.
