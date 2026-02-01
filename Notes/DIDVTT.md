# Difference in Difference with variation in treatment timing

## Introduction

There are two differences for a difference in difference. 

The first is the difference between a measurement after an intervention and the measurement before an intervention.

For example, score in post-test minus the score in pre-test gives the improvements.

The second difference is the difference between the first difference for an experimental group and the control group. This is what we use in a t-test for example. 

This is also the estimate for $\beta$ in this linear regression :

$$
y_{i,t} = \gamma + \gamma_i T_i + \gamma_t P_t + \beta T_iP_t + \epsilon_{i,t}
$$

where :

- $y_{i,t}$ is the measurement for person $i$ at time $t$
- $T_i$ is an indicator function that tells whether the person was in the experiment group (1) or the control group (0)
- $P_t$ is an indicator function that tells whether the time $t$ is after the intervention or before it.
- $\epsilon_{i,t}$ is the error term
- $\gamma,\gamma_i,\gamma_t,\beta$ are parameters to fit to the data. 

Taking the first difference gives :

$$
\Delta y_i = \gamma_t + \beta T_i + \epsilon_{i}
$$

where $\epsilon_i$ , being the sum/difference of two Guassian random variables is also a Gaussian random variable.

From here, one can apply the least squares minimisation technique and see that $\beta$ is the DiD we computed via simple arithmetic.

This is for a "2*2" case where we only have 2 variables (person, time) with 2 states (exper./contr. and pre/post) to worry about. The parameters $\gamma_i, \gamma_t$ are global in this case.

In a more general case, we may have many groups and many durations and timings of intervention. In that case, we have :

$$
y_{i,t} = \alpha_i + \alpha_t + \beta D_{i,t} + \epsilon_{i,t}
$$

Here,

- $\alpha_i$ is a _local_ parameter specific to the group $i$
- $\alpha_t$ is again a _local_ parameter specific to a time of measurement $t$
- $D_{i,t}$ is an indicator variable that is 1 when the group $i$ is either _going through_ with the intervention or _gone through_ the intervention. Bascally, it is 0 before the intervention starts and 1 after that.
- $\epsilon_{i,t}$ is the error term.

This regression is called the Two-way-fixed-effects-DD (TWFEDD) estimator. 

In practice, a lot of one hot encoding in used and this just becomes a linear regression. 

Now, define a mini-2*2 comparsion estimate as the $\beta$ obtained from doing the standard DiD for groups $i,j$ at times $t_a,t_b$ . Just for clarity, call this DiD as $\beta_{i,j,a,b}$ . Clearly, if the study had $n$ groups and $m$ times of measurement, then we have maximum of $\frac{1}{4}n(n-1)(m)(m-1)$ of such $\beta_{i,j,a,b}$. (Of course, in reality, we might have only two or three readings for a group and so the actual number is much lower). 

Each of these has a "variance" associated with it, which is yet to be defined properly. 

The Goodman-Bacon decomposition is maths showing that the final $\beta$ is an average of $\beta_{i,j,a,b}$ , weighted according to these "variance"s. It also shows that some "wrong" comparisons are also included in this average. 