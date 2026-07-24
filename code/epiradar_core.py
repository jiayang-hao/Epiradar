"""EpiRadar 核心估计模块（真实数据重做版 v5.0）

方法学依据（全部真实文献）：
  - EAKF: Anderson JL. Mon Wea Rev, 2001, 129(12):2884-2903
  - 自适应协方差膨胀: Miyoshi T. Mon Wea Rev, 2011, 139(5):1519-1535
  - NUTS 金标准: NumPyro (Hoffman & Gelman, 2014)
  - PSIS-LOO-CV: Vehtari A et al. Stat Comput, 2017, 27:1413-1432
  - 更新方程 R(t): Cori A et al. Am J Epidemiol, 2013, 178(9):1505-1512
"""
from __future__ import annotations

from dataclasses import dataclass

import jax
import jax.numpy as jnp
import numpy as np
import numpyro
import numpyro.distributions as dist
from numpyro.infer import MCMC, NUTS

jax.config.update("jax_enable_x64", True)


# ---------------------------------------------------------------- 生成间隔
def serial_interval_pmf(mean_days: float = 5.0, sd_days: float = 3.0,
                        step_days: int = 7, n_steps: int = 6) -> np.ndarray:
    """Gamma 生成间隔在周分辨率下的离散 PMF（COVID-19: mean≈5d, sd≈3d）。

    Args:
        mean_days: 生成间隔均值（天）。
        sd_days: 生成间隔标准差（天）。
        step_days: 时间步长（天），周数据为 7。
        n_steps: 保留的周数。

    Returns:
        归一化 PMF，长度为 n_steps，w[0] 对应上周→本周的传播。
    """
    shape = (mean_days / sd_days) ** 2
    scale = sd_days**2 / mean_days
    from scipy.stats import gamma as gamma_dist
    edges = np.arange(0, (n_steps + 1) * step_days, step_days)
    w = np.diff(gamma_dist.cdf(edges, a=shape, scale=scale))
    return w / w.sum()


def renewal_potential(cases: np.ndarray, w: np.ndarray) -> np.ndarray:
    """更新方程势能 Λ_t = Σ_s C_{t-s} w_s（Cori et al. 2013）。"""
    lam = np.zeros_like(cases, dtype=float)
    for s in range(1, len(w) + 1):
        lam[s:] += cases[:-s] * w[s - 1]
    return lam


# ---------------------------------------------------------------- EAKF
@dataclass
class EAKFResult:
    """EAKF 估计结果容器。"""
    r_mean: np.ndarray       # R(t) 后验均值
    r_lower: np.ndarray      # 95% CI 下界
    r_upper: np.ndarray      # 95% CI 上界
    inflation: np.ndarray    # 自适应膨胀系数序列


def eakf_rt(cases: np.ndarray, w: np.ndarray, n_ens: int = 300,
            k_obs: float = 10.0, inflation_sd: float = 0.02,
            seed: int = 42) -> EAKFResult:
    """EAKF 估计时变 R(t)，对数状态 + Miyoshi(2011) 自适应膨胀。

    观测模型：C_t ~ NegBinomial(mu_t, k_obs)，mu_t = R_t * Λ_t。
    对 NB 计数用 Gaussian 近似的更新步（对数变换后方差稳定化），
    观测方差由 delta 方法从 NB 矩推出——比纯高斯假设诚实。

    Args:
        cases: 周病例计数。
        w: 生成间隔 PMF（serial_interval_pmf）。
        n_ens: 集合成员数。
        k_obs: 观测 NB 离散参数。
        inflation_sd: 膨胀系数随机游走噪声（Miyoshi 2011）。
        seed: 随机种子（可复现）。

    Returns:
        EAKFResult，含 R(t) 均值与 95% CI。
    """
    rng = np.random.default_rng(seed)
    lam = renewal_potential(cases, w)
    T = len(cases)
    log_r = rng.normal(np.log(1.0), 0.3, size=n_ens)
    infl = np.ones(n_ens)
    r_mean = np.full(T, np.nan)
    r_lo = np.full(T, np.nan)
    r_hi = np.full(T, np.nan)
    infl_rec = np.full(T, np.nan)

    for t in range(1, T):
        if lam[t] <= 0:
            continue
        # 预报步：随机游走 + 自适应膨胀
        log_r = log_r + rng.normal(0, 0.05, size=n_ens)
        infl = np.clip(infl + rng.normal(0, inflation_sd, size=n_ens), 1.0, 1.5)
        ens = np.exp(log_r)
        fc_mean, fc_var = ens.mean(), ens.var(ddof=1)
        # 观测方差（NB 矩 → R 空间）
        mu = fc_mean * lam[t]
        obs_var_r = (mu + mu**2 / k_obs) / lam[t] ** 2
        # EAKF 确定性更新（Anderson 2001, eq. for moments）
        k_gain = fc_var * infl.mean() / (fc_var * infl.mean() + obs_var_r)
        innov = cases[t] / lam[t] - fc_mean
        post_mean = fc_mean + k_gain * innov
        post_var = (1 - k_gain) * fc_var * infl.mean()
        # 集合成员确定性调整（均值/方差匹配）
        z = (ens - fc_mean) / np.sqrt(fc_var + 1e-12)
        ens_post = post_mean + z * np.sqrt(post_var + 1e-12)
        ens_post = np.clip(ens_post, 1e-3, 20.0)
        log_r = np.log(ens_post)
        r_mean[t] = post_mean
        r_lo[t] = np.percentile(ens_post, 2.5)
        r_hi[t] = np.percentile(ens_post, 97.5)
        infl_rec[t] = infl.mean()
    return EAKFResult(r_mean, r_lo, r_hi, infl_rec)


# ---------------------------------------------------------------- NUTS 金标准
def nb_renewal_model(cases: np.ndarray, lam: np.ndarray,
                     time_varying_k: bool = False,
                     obs_mask: np.ndarray | None = None) -> None:
    """NumPyro NB 更新方程模型（NUTS 金标准）。

    M1 (time_varying_k=False): logR 随机游走 + 固定 k
    M3 (time_varying_k=True):  logR 与 logk 双随机游走
    先验: RW 尺度固定 0.2（正则化的弱信息选择；层级 HalfNormal 在短序列
          上产生 funnel 几何导致不收敛，已实测弃用）。
    obs_mask: 布尔数组，True=进入似然（用于 blocked K-fold 交叉验证）。
    """
    T = len(cases)
    log_r = numpyro.sample(
        "log_r", dist.GaussianRandomWalk(scale=0.2, num_steps=T))
    if time_varying_k:
        log_k = numpyro.sample(
            "log_k", dist.GaussianRandomWalk(scale=0.2, num_steps=T))
    else:
        log_k = numpyro.sample("log_k", dist.Normal(jnp.log(5.0), 1.0))
    r = jnp.exp(log_r)
    k = jnp.exp(log_k)
    mu = jnp.clip(r * lam, 1e-9)
    if k.ndim < mu.ndim:  # 固定 k：对齐样本批次维度
        k = jnp.expand_dims(k, -1)
    if obs_mask is None:
        # 默认掩码：仅 Λ_t > 0 的周进入似然（更新方程标准做法，
        # 无历史的起始周 mu≡0，与参数无关）
        obs_mask = lam > 0
    with numpyro.handlers.mask(mask=jnp.asarray(obs_mask, dtype=bool)):
        numpyro.sample("obs", dist.NegativeBinomial2(mean=mu,
                                                     concentration=k),
                       obs=jnp.asarray(cases, dtype=jnp.float64))


def run_nuts(cases: np.ndarray, w: np.ndarray, time_varying_k: bool = False,
             obs_mask: np.ndarray | None = None,
             n_warmup: int = 2000, n_samples: int = 4000, n_chains: int = 4,
             seed: int = 0):
    """运行 NUTS 并返回 (mcmc, idata)。调用方负责 ArviZ 诊断。"""
    import arviz as az
    lam = renewal_potential(cases, w)
    lam_j = jnp.asarray(lam)
    kernel = NUTS(nb_renewal_model, dense_mass=False,
                  target_accept_prob=0.95)
    mcmc = MCMC(kernel, num_warmup=n_warmup, num_samples=n_samples,
                num_chains=n_chains, chain_method="sequential",
                progress_bar=False)
    rng_key = jax.random.PRNGKey(seed)
    mcmc.run(rng_key, cases=jnp.asarray(cases, dtype=jnp.float64),
             lam=lam_j, time_varying_k=time_varying_k,
             obs_mask=obs_mask)
    idata = az.from_numpyro(mcmc)
    return mcmc, idata


# ---------------------------------------------------------------- Fisher 信息
def fisher_information_mc(cases: np.ndarray, w: np.ndarray, r0: float,
                          k0: float, n_rep: int = 300, seed: int = 7
                          ) -> np.ndarray:
    """Monte Carlo 期望 Fisher 信息矩阵 I(logR, logk)。

    在参数真值处重复模拟 NB 更新方程数据，对 log-likelihood 取
    Hessian 的负期望（jax.hessian 精确计算）。用于量化审稿人要求的
    (R, k) 联合可识别性上限。

    Returns:
        2x2 信息矩阵（参数顺序: logR, logk）。
    """
    lam = jnp.asarray(renewal_potential(cases, w))
    rng = np.random.default_rng(seed)

    def loglik(theta, obs):
        log_r, log_k = theta
        mu = jnp.clip(jnp.exp(log_r) * lam, 1e-9)
        k = jnp.exp(log_k)
        ll = dist.NegativeBinomial2(mean=mu, concentration=k).log_prob(obs)
        return jnp.sum(ll)

    hess_fn = jax.hessian(loglik)
    theta0 = jnp.array([np.log(r0), np.log(k0)])
    info_sum = np.zeros((2, 2))
    mu0 = r0 * np.asarray(lam)
    for i in range(n_rep):
        # NB 抽样: Gamma-Poisson 混合
        g = rng.gamma(shape=k0, scale=mu0 / k0)
        obs = rng.poisson(np.clip(g, 0, None))
        h = np.asarray(hess_fn(theta0, jnp.asarray(obs, dtype=jnp.float64)))
        info_sum += -h
    return info_sum / n_rep


# ------------------------------------------------- blocked K-fold 交叉验证
def blocked_kfold_elpd(cases: np.ndarray, w: np.ndarray,
                       time_varying_k: bool = False, n_folds: int = 5,
                       n_warmup: int = 1000, n_samples: int = 1500,
                       n_chains: int = 4, seed: int = 0
                       ) -> dict:
    """分块 K-fold 交叉验证（时间序列状态空间模型的正确 CV）。

    标准 PSIS-LOO 对逐点随机游走模型失效（每个隐状态几乎独占一个
    观测 → Pareto k 退化）。此处按连续周块留出，重新拟合后在留出块上
    计算逐点 log predictive density，汇总为 elpd ± SE。

    Args:
        cases: 周病例计数。
        w: 生成间隔 PMF。
        time_varying_k: M3 开关。
        n_folds: 折数（连续块）。

    Returns:
        dict(elpd, se, fold_elpds, pointwise_lpd)
    """
    from numpyro.infer import log_likelihood
    T = len(cases)
    lam = renewal_potential(cases, w)
    valid = lam > 0  # 仅 Λ_t>0 的周参与似然（训练与留出两侧一致）
    fold_edges = np.linspace(0, T, n_folds + 1).astype(int)
    pointwise = np.full(T, np.nan)
    fold_elpds = []
    for f in range(n_folds):
        lo, hi = fold_edges[f], fold_edges[f + 1]
        mask = np.ones(T, dtype=bool)
        mask[lo:hi] = False
        train_mask = mask & valid
        test_mask = (~mask) & valid
        if test_mask.sum() == 0:
            fold_elpds.append(0.0)
            continue
        mcmc, _ = run_nuts(cases, w, time_varying_k=time_varying_k,
                           obs_mask=train_mask, n_warmup=n_warmup,
                           n_samples=n_samples, n_chains=n_chains,
                           seed=seed + f)
        post = mcmc.get_samples(group_by_chain=False)
        ll = log_likelihood(nb_renewal_model, post,
                            cases=jnp.asarray(cases, dtype=jnp.float64),
                            lam=jnp.asarray(lam),
                            time_varying_k=time_varying_k,
                            obs_mask=test_mask)  # 仅留出块进入似然
        lpd = np.asarray(ll["obs"])  # (n_total_samples, T)，训练块为 0
        # log-mean-exp 逐点 lpd
        from scipy.special import logsumexp
        pw = logsumexp(lpd, axis=0) - np.log(lpd.shape[0])
        pointwise[lo:hi] = pw[lo:hi]
        fold_elpds.append(float(pw.sum()))
        print(f"  fold {f + 1}/{n_folds}: 留出周 {lo}-{hi - 1}, "
              f"elpd={pw.sum():.2f}", flush=True)
    elpd = float(np.nansum(pointwise))
    se = float(np.nanstd(fold_elpds) * np.sqrt(n_folds))
    return {"elpd": elpd, "se": se, "fold_elpds": fold_elpds,
            "pointwise_lpd": pointwise.tolist()}
