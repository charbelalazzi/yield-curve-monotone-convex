import numpy as np

def discrete_forwards(tau, r):
    mats = [0] + list(tau)
    rates = [0] + list(r)
    f_discrete=[]
    for i in range(1, len(mats)):
        f_d = (mats[i]*rates[i] - mats[i-1]*rates[i-1])/(mats[i]-mats[i-1])
        f_discrete.append(f_d)
    return np.array(f_discrete)

def clamp(x, lo, hi):
    return max(lo, min(x, hi))

def node_forwards(tau, f_d):
    mats = [0] + list(tau)
    f_nodes =[]
    for i in range(1, len(mats)-1):
        h_left  = mats[i]   - mats[i-1]
        h_right = mats[i+1] - mats[i]
        span    = mats[i+1] - mats[i-1]
        f_i = (h_left/span)*f_d[i] + (h_right/span)*f_d[i-1]
        f_i = clamp(f_i, 0, 2*min(f_d[i-1], f_d[i]))
        f_nodes.append(f_i)

    f_0 = f_d[0] - 0.5*(f_nodes[0] - f_d[0])
    f_0 = clamp(f_0, 0, 2*(f_d[0]))

    f_n = f_d[-1] - 0.5*(f_nodes[-1] - f_d[-1])
    f_n = clamp(f_n, 0, 2*(f_d[-1]))

    f_nodes.insert(0, f_0)
    f_nodes.append(f_n)
    return np.array(f_nodes)

def classify(g0, g1):
    """
    --- Degeneracy guard: must run BEFORE the g0*g1 < 0 block -------------
    
    Case 4 splits the interval at eta = g1/(g0+g1) and fits a parabola on
    each side. The widths are crossed -- the left piece spans eta = g1/(g0+g1)
    and the right spans 1-eta = g0/(g0+g1) -- so when one deviation vanishes,
    the piece carrying THE OTHER endpoint is squeezed to zero width and that
    endpoint is lost:
    
        g1 = 0 -> eta = 0 -> left piece gone  -> returns g = 0, g0 dropped silently
        g0 = 0 -> eta = 1 -> right piece gone -> ZeroDivisionError at x = 1

    This is reachable, not theoretical: two equal adjacent discrete forwards
    make the node blend return that same value, so g1 comes out exactly zero.
    Equal adjacent quotes are routine at the short end. Such a pair never
    reaches cases 1-3 by itself, since g0*g1 is then 0, which is not < 0.
    The guard also has to precede case 2, whose pivot (g1+2*g0)/(g1-g0)
    tends to 1 as g0 -> 0 and divides by the vanishing 1-n.
    
    Two tests, two kinds of tolerance, because they ask different questions:
      both zero -> ABSOLUTE. No second deviation to measure against, so there
        is no scale. Float noise in a g that should be exactly zero measures
        ~7e-18; the smallest real deviation is ~5e-7 (forwards 0.01bp apart).
      one zero  -> RELATIVE. The question is whether one deviation is
        negligible *compared to the other*, which is what collapses eta.
    
    Exactly one vanishing routes to case 1, the base quadratic: it is the only
    one of the four shapes still satisfying g(0)=g0, g(1)=g1 and the zero
    integral there (case 2 delivers (5/9)*g0 at the left node, case 3 has the
    same eta = 0 disease). Nothing is sacrificed by giving up monotonicity --
    with one deviation zero, no monotone g can reprice at all.
    """
    gd0 = -4*g0 - 2*g1 # g'(0)
    gd1 = 2*g0 + 4*g1 # g'(1)
    ATOL = 1e-15   # absolute floor (assumes rates in decimal)
    RTOL = 1e-12   # relative
    scale = max(abs(g0), abs(g1))
    if scale < ATOL:
        return 0
    if abs(g0) < RTOL*scale or abs(g1) < RTOL*scale:
        return 1
    if((g0 * g1 < 0)):
        if ((gd0 * gd1 >= 0)):
            return 1
        elif (abs(g0) < abs(g1)):
            return 2
        else:
            return 3
    return 4



def g_eval(x, g0, g1):
    if (x < 0 or x > 1):
        raise ValueError(f"x must be in [0, 1], got {x}")
    classification = classify(g0, g1)
    if (classification == 0):
        gx = g0
    if (classification == 1):
        gx = g0*(1 - 4*x + 3*x**2) + g1*(-2*x + 3*x**2)
    if (classification == 2):
        n = (g1+2*g0)/(g1-g0)
        if x < n:
            gx = g0
        else:
            gx = g0 + (g1-g0)*((x-n)/(1-n))**2
    if (classification == 3):
        n = 3*g1/(g1-g0)
        if x > n:
            gx = g1
        else:
            gx = g1 + (g0 - g1)*((n-x)/n)**2
    if (classification == 4):
        n = g1/(g0+g1)
        a = -(g0*g1)/(g0+g1)
        if x < n:
            gx = a + (g0 - a)*((n-x)/n)**2
        else: 
            gx = a + (g1 - a)*((x-n)/(1-n))**2
    return gx

def g_integral(x, g0, g1):
    """
    Closed form of int_0^x g(u) du. Mirrors g_eval case for case.
    G(0) = 0 and G(1) = 0 in every case; the second is the monotone
    convex property that makes the pillar sums telescope.
    """
    if x < 0 or x > 1:
        raise ValueError(f"x must be in [0, 1], got {x}")

    c = classify(g0, g1)

    if c == 0:
        return g0 * x

    if c == 1:
        return g0 * (x - 2*x**2 + x**3) + g1 * (x**3 - x**2)

    if c == 2:
        n = (g1 + 2*g0) / (g1 - g0)
        if x <= n:
            return g0 * x
        return g0 * x + (g1 - g0) * (x - n)**3 / (3 * (1 - n)**2)

    if c == 3:
        n = 3*g1 / (g1 - g0)
        if x <= n:
            return g1 * x + (g0 - g1) * (n**3 - (n - x)**3) / (3 * n**2)
        G_n = g1 * n + (g0 - g1) * n / 3
        return G_n + g1 * (x - n)

    # c == 4
    n = g1 / (g0 + g1)
    a = -(g0 * g1) / (g0 + g1)
    if x <= n:
        return a * x + (g0 - a) * (n**3 - (n - x)**3) / (3 * n**2)
    G_n = a * n + (g0 - a) * n / 3
    return G_n + a * (x - n) + (g1 - a) * (x - n)**3 / (3 * (1 - n)**2)


def build_curve(tau, r):          # do the expensive work ONCE
    f_d = discrete_forwards(tau, r)
    f_nodes = node_forwards(tau, f_d)
    mats = [0] + list(tau)
    return mats, f_d, f_nodes


def inst_forward(t, mats, f_d, f_nodes):
    if t > mats[-1]:
        f = f_nodes[-1]
        return f
    i = np.searchsorted(mats, t, side='right') # finding the interval where "t" is located
    i = max(1, min(i, len(mats) - 1)) # clamp to a valid interval
    g0 = f_nodes[i-1] - f_d[i-1]
    g1 = f_nodes[i] - f_d[i-1]
    x = (t - mats[i-1])/(mats[i] - mats[i-1])
    f = f_d[i-1] + g_eval(x, g0, g1)
    return f


def zero_rate(T, mats, f_d, f_nodes):
    if T <= 0:
        raise ValueError("T must be > 0")
    acc = 0.0
    if T > mats[-1]:
        for j in range(1, len(mats)):                       # complete intervals
            acc += (mats[j] - mats[j-1]) * f_d[j-1]
        acc += (T - mats[-1]) * f_nodes[-1]
        return acc / T
    i = int(np.searchsorted(mats, T, side='right'))
    i = max(1, min(i, len(mats) - 1))          # same clamp as inst_forward

    for j in range(1, i):                       # complete intervals
        acc += (mats[j] - mats[j-1]) * f_d[j-1]

    h  = mats[i] - mats[i-1]                    # partial interval
    x  = (T - mats[i-1]) / h
    g0 = f_nodes[i-1] - f_d[i-1]
    g1 = f_nodes[i]   - f_d[i-1]
    acc += (T - mats[i-1]) * f_d[i-1] + h * g_integral(x, g0, g1)

    return acc / T


