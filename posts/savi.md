---
layout: page
title: Sequential Anytime-Valid Inference
permalink: /posts/SAVI/
hide: true
---

## Motivation
Classical statistical hypothesis testing assumes that the sample size is fixed in advance. Under this paradigm, a researcher collects exactly $n$ observations, computes a test statistic, and either rejects or fails to reject the null hypothesis $H_0$. The significance level $\alpha$ guarantees that the probability of a false positive is at most $\alpha$, but only when $n$ is predetermined.

In practice, data often arrive sequentially. In such settings, it is natural to ask whether one can make decisions on the fly, stopping as soon as the evidence is compelling. Such use case is particularly relevant in scenarios where sampling is expensive, such as scientific experiments

### The Problem with Naive Sequential Peeking

To motivate SAVI, consider a simple two-sided test with significance level $\alpha = 0.05$.

As a concrete example, suppose a researcher checks the p-value at $n = 100$ observations, and if the result is not significant, collects 50 more and checks again at $n = 150$. The actual Type I error of this two-stage peeking rule is:

$$
P_{H_0}(\text{reject})
= \underbrace{P_{H_0}(p_{100} \leq 0.05)}_{= 0.05}
+ \underbrace{P_{H_0}(p_{100} > 0.05,\; p_{150} \leq 0.05)}_{> 0}
\approx 0.083.
$$

More generally, we can make a union bound argument:

$$
P_{H_0}\!\left(\exists\, t \in \{1,\ldots,n\} : p_t \leq \alpha\right)
\;\leq\; \sum_{t=1}^{n} P_{H_0}(p_t \leq \alpha)
\;=\; n\alpha,
$$

which grows as the number of peeks $n$ increases (in reality correlations make this bound loose, but the inflation is real, reaching over 40% at 200 peeks in simulation).


### Martingales and Ville's Inequality

The fundamental result that enables valid sequential testing is the following.

> **Theorem (Ville, 1939).** Let $(M_t)_{t \geq 0}$ be a non-negative supermartingale with $M_0 = 1$. Then for any $\alpha \in (0,1)$:
>
> $$
> P\!\left(\sup_{t \geq 0} M_t \geq \frac{1}{\alpha}\right) \leq \alpha.
> $$

**Proof.** Define the stopping time

$$
T = \inf\left\{t \geq 0 : M_t \geq \tfrac{1}{\alpha}\right\},
$$

so that $T$ is the first time the process crosses the threshold (and $T = \infty$ if it never does). For an arbitrary but fixed finite horizon $k$, define the truncated stopping time

For an arbitrary but fixed finite horizon $k$, define the truncated stopping time

$$
\tau_k = \min(T, k).
$$

Since $\tau_k \leq k$ by construction, $\tau_k$ is a *bounded* stopping time, and the OST applies:

$$
\mathbb{E}[M_{\tau_k}] \leq M_0 = 1.
$$

Now, the event $\{T < k\}$ (the threshold is reached before step $k$) implies $\tau_k = T$, so $M_{\tau_k} = M_T \geq 1/\alpha$ by definition of $T$. Applying Markov's inequality to $M_{\tau_k}$:

$$
P(T < k)
\;\leq\; P\!\left(M_{\tau_k} \geq \frac{1}{\alpha}\right)
\;\leq\; \alpha \cdot \mathbb{E}[M_{\tau_k}]
\;\leq\; \alpha \cdot 1 = \alpha.
$$

Since this holds for every $k$, we take $k \to \infty$:

$$
  P\!\left(\sup_{t \geq 0} M_t \geq \frac{1}{\alpha}\right)
  = P(T < \infty)
  = \lim_{k \to \infty} P(T < k)
  \leq \alpha. 
$$

Ville's inequality is a *uniform* bound over the entire trajectory, in contrast to Markov's inequality which gives $P(M_t \geq 1/\alpha) \leq \alpha$ at a single fixed time $t$.

### The Likelihood Ratio Process

For simple hypotheses $H_0 : q_0$ versus $H_1 : q_1$ with i.i.d. observations $X_1, X_2, \ldots$, the **likelihood ratio process** is defined as:

$$
M_t = \prod_{k=1}^{t} \frac{q_1(X_k)}{q_0(X_k)}, \qquad M_0 = 1.
$$

Each factor $q_1(X_k)/q_0(X_k)$ is the likelihood ratio for a single observation. A factor greater than 1 means $X_k$ was more likely under $H_1$; a factor less than 1 means it was more likely under $H_0$. Since it is a product of non-negative terms, $M_t \geq 0$ always.

**Martingale property under $H_0$.** Writing $M_t = M_{t-1} \cdot q_1(X_t)/q_0(X_t)$ and using the independence of $X_t$ from $X_1, \ldots, X_{t-1}$:

$$
\begin{aligned}
\mathbb{E}_{H_0}[M_t \mid X_1,\ldots,X_{t-1}]
&= M_{t-1} \cdot \mathbb{E}_{H_0}\!\left[\frac{q_1(X_t)}{q_0(X_t)}\right] \\
&= M_{t-1} \cdot \int \frac{q_1(x)}{q_0(x)} \, q_0(x) \, dx \\
&= M_{t-1} \cdot \int q_1(x) \, dx \\
&= M_{t-1}.
\end{aligned}
$$

Thus $M_t$ is a martingale (and hence a supermartingale) under $H_0$, so we can use Ville's inequality.

**From martingale to hypothesis test.** Since $M_t$ satisfies the conditions of Ville's inequality, we immediately obtain a valid sequential test via the following decision rule: *reject $H_0$ the first time $M_t \geq 1/\alpha$*. Ville's inequality directly gives

$$
P_{H_0}\!\left(\exists\, t : M_t \geq \frac{1}{\alpha}\right) \leq \alpha,
$$

so Type I error is controlled at level $\alpha$ no matter when we stop. This is the key point of SAVI: any non-negative supermartingale under $H_0$ can serve as the "test statistic" of a valid sequential test, with the threshold $1/\alpha$ acting as the critical value.

TODO:
* case for composite nulls
* power analysis
* [Hypothesis Testing with E-values](https://www.stat.cmu.edu/~aramdas/ebook-final.pdf)

