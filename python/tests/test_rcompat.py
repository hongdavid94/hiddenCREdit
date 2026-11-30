import numpy as np

from hiddencredit.rcompat import RRandom, optim_bfgs, optimize_brent, qnorm, quantile7, uniroot


def test_r_rng_matches_known_r_values():
    # R 4.5: set.seed(1); runif(3); rnorm(2); sample.int(10, 3, TRUE)
    r = RRandom(1)
    assert np.allclose(r.runif(3), [0.2655086631421, 0.3721238996368, 0.5728533633519], atol=1e-12)
    r = RRandom(1)
    assert np.allclose(r.rnorm(2), [-0.6264538107423, 0.1836433242221], atol=1e-12)


def test_qnorm_and_quantile():
    assert abs(qnorm(0.975) - 1.959963984540054) < 1e-15
    assert np.allclose(quantile7([3, 1, 4, 1, 5, 9, 2, 6], [0.025, 0.975]), [1.0, 8.475])


def test_optimizers():
    p, v, fail = optim_bfgs(np.array([-1.2, 1.0]), lambda x: 100 * (x[1] - x[0] ** 2) ** 2 + (1 - x[0]) ** 2,
                            lambda x: np.array([-400 * x[0] * (x[1] - x[0] ** 2) - 2 * (1 - x[0]), 200 * (x[1] - x[0] ** 2)]))
    assert np.allclose(p, [1, 1], atol=1e-3)
    x, _ = optimize_brent(lambda t: (t - 2) ** 2, 0, 5)
    assert abs(x - 2) < 1e-4
    assert abs(uniroot(lambda t: t ** 3 - 8, 0, 5, tol=1e-10) - 2) < 1e-8
