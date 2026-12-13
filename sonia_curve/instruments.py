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