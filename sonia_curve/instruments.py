import numpy as np
from scipy.optimize import brentq
from .curve import build_curve, zero_rate

class Deposit:
    def __init__(self, maturity, rate):
        self.maturity = maturity
        self.rate = rate
    def solve_node(self, nodes):
        DF = 1/(1 + self.rate * self.maturity) # simple interest. T = Maturity
        return -np.log(DF)/self.maturity # Continuous Zero rates


class OIS:
    def __init__(self, maturity, rate, freq=1):
        self.maturity = maturity
        self.rate = rate
        self.freq = freq

    def payment_schedule(self):
        n = int(round(self.maturity * self.freq))
        return [k for k in range (1, n+1)] # Returning the payment dates, ex: annual: [1,2,...,T]

    def model_rate(self, nodes):
        mats, f_d, f_nodes = build_curve ([m for m, _ in nodes], [r for _, r in nodes])
        DF = lambda t: np.exp(-zero_rate(t, mats, f_d, f_nodes)*t)
        sched = self.payment_schedule()
        annuity = sum(DF(y) for y in sched)
        return(1 - DF(self.maturity)) / annuity

    def solve_node(self, node):
        err = lambda r: self.model_rate(sorted(node + [(self.maturity, r)])) - self.rate
        return brentq(err, 0.0 ,0.20) # zero rate in [0%, 20%]


def calibrate (instruments):
    instruments = sorted(instruments, key=lambda i: i.maturity)
    nodes=[]
    for inst in instruments:
        r = inst.solve_node(nodes)
        nodes = sorted(nodes + [(inst.maturity, r)])
    mats, f_d, f_nodes = build_curve ([m for m, _ in nodes], [r for _, r in nodes])
    for i, f in enumerate(f_d):
        if (f <= 0):
            print(f"WARNING: negative forward {f:.4%} between {mats[i]:.4f}y and {mats[i+1]:.4f}y")
    return nodes


def repricing_errors(nodes, instruments):
    """Model par rate minus market quote, per OIS. Deposits solve exactly."""
    mats, f_d, f_nodes = build_curve([m for m, _ in nodes], [r for _, r in nodes])
    df = lambda t: np.exp(-zero_rate(t, mats, f_d, f_nodes) * t)
    return {inst.maturity:
            (1 - df(inst.maturity)) / sum(df(t) for t in inst.payment_schedule()) - inst.rate
            for inst in instruments if isinstance(inst, OIS)}


def calibrate_iterated(instruments, tol=1e-8, max_passes=10):
    """Repeat the bootstrap until every instrument reprices to within tol.

    A single pass places each node against the nodes to its LEFT only, because
    later instruments do not exist yet. Monotone convex interpolation is not
    local, so adding a node reshapes the forwards in the intervals before it
    and the earlier instruments stop repricing. Each further pass re-solves
    every node against the full node set, which converges quickly.
    """
    insts = sorted(instruments, key=lambda i: i.maturity)
    nodes = calibrate(insts)
    for _ in range(max_passes):
        worst = max(abs(e) for e in repricing_errors(nodes, insts).values())
        if worst < tol:
            return nodes
        for inst in insts:
            others = [(m, r) for m, r in nodes if m != inst.maturity]
            nodes = sorted(others + [(inst.maturity, inst.solve_node(others))])
    raise RuntimeError(f"calibration did not converge: worst error {worst * 1e4:.6f} bp")