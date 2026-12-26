# Protocol: "two groups exist, and membership is related to the covariate"

Written on 26 December 2026, before the program of this example (`examples/mixture_regression.py`) was written. All data are simulated.
Drafted by an AI assistant (Claude) under the direction of DoYong Kim.

## 1. What is already known
An earlier example (`examples/toy_mixture.py`) has a similar plan. Its results for two scenarios are known (N = 300, R = 200, direct effect
0 / 0.1 / 0.2 / 0.3 / 0.4). Rule without the one-class model: conclusion reached in 1.00 at every value where it is true, and in
.07 / .17 / .47 / .66 / .80 without classes. Rule with the one-class model: .97 / .99 / .97 / .94 / .74 where it is true, and .00 without classes.
The present example repeats these two scenarios with a new program, new seeds, and more data sets, and adds two scenarios that have not been
simulated: classes that are unrelated to the covariate, and three classes. No result for the two added scenarios has been seen.

## 2. The plan
Four indicators and one covariate z are observed for N = 300 persons. Gaussian mixtures with unrestricted covariance matrices are fitted
to the standardized indicators. BIC chooses the number of classes. The two-class solution assigns each person to the more probable class,
and a logistic regression relates the assignment to z (Wald test, two-sided, alpha = .05).
- Rule 1 (planned): BIC chooses among two to four classes.
- Rule 2 (revised): BIC chooses among one to four classes.

Endings: one class; two classes, related to z (target: BIC chooses two classes and the slope is significant); two classes, not related;
three or more classes; failed fit.

## 3. Populations
z is standard normal. The indicators are normal with SD 1 within a class and independent given class and z. A direct effect b of z on every
indicator takes the values 0, 0.1, 0.2, 0.3, and 0.4.

| Scenario | Classes | Membership | Conclusion |
|---|---|---|---|
| two classes, related | means 0 and +2 on every indicator (distance 4 SD) | P(class 2) = logistic(-0.95 + 0.8 z) | true |
| no classes | one | - | false |
| two classes, unrelated | as in the first row | P(class 2) = .30 for everybody | false |
| three classes | means 0; +2 on every indicator; +2, +2, -2, -2 | P(class 2 or 3) = logistic(-0.95 + 0.8 z), then 2 or 3 with probability 1/2 | false |

The values follow the earlier example and are assumptions. "Two groups exist" is false if there are fewer or more than two; "membership is
related to z" is false if the slope is zero. A smaller distance between classes and other class sizes are not examined.

## 4. Criteria
The target is reached in at least .80 of data sets where the conclusion is true and in at most .05 in every false scenario. A rate within two
Monte Carlo standard errors of its threshold is undetermined. The criteria apply to each rule and each value of b.

## 5. Runs
R = 1,000 data sets per scenario and value of b (MCSE .007 at .05, at most .016). Seed 20261230 for every value of b. Both rules are applied
to the same fits. Failed fits count as not reaching the target.

## 6. Check of the code
The program will use its own EM algorithm for speed. On 20 data sets (five per scenario, b = 0.2, seed 1) the BIC of each number of classes is
compared with scikit-learn (`GaussianMixture`, two starts, tolerance 1e-8). The program passes if the number of classes chosen by each
rule is the same in at least 19 of the 20 data sets and if, for one and two classes, no BIC is more than 0.1 above that of scikit-learn. If it
does not pass, the program is corrected before the full run, and the correction is reported.

## 7. Expected results
- The two known scenarios give the pattern of section 1 within simulation error.
- Classes unrelated to z: about .05 at b = 0 for both rules, because the two classes are well separated and the slope is zero; a rate above .05
  for larger b, because the direct effects of z influence the assignment. The size of this rate is not predicted.
- Three classes: near 0 for both rules, because BIC chooses three classes.
- Therefore neither rule meets all criteria at every value of b.

Everything added after the results are known will be labeled as added.
