"""Pair homometry, exact three-cap Maxwell coefficient checks, and rigorous margins."""
import cmath
from itertools import permutations, product
from math import ceil, cos, exp, floor, pi, sin, sqrt

A = list(product((0, 1), repeat=3))
B = [bits for bits in A if sum(bits) % 2 == 0]
NEAR = (-1, 0, 1)
FAR = (50, 100, 150)
CAP = 1e-4


def lower6(value):
    """Report a six-decimal lower bound, rounded outwards."""
    return floor(1e6*value)/1e6


def upper6(value):
    return ceil(1e6*value)/1e6


def positions(bits, hyper):
    return [NEAR[j] if b else FAR[j] for j,b in enumerate(bits) if hyper or b]


def avg(items):
    return sum(items)/len(items)


def check_motifs():
    for hyper in (False, True):
        for x in NEAR + (FAR if hyper else ()):
            for y in NEAR + (FAR if hyper else ()):
                for first, second in [(A,B)]:
                    moment = lambda law: avg([(x in positions(b,hyper) and y in positions(b,hyper))
                                              for b in law])
                    assert moment(first) == moment(second)
        for q in (0.,0.035,0.93,2.4,6.1):
            means = []
            for law in (A,B):
                means.append(avg([abs(sum(cmath.exp(1j*q*z) for z in positions(b,hyper)))**2
                                  for b in law]))
            assert abs(means[0]-means[1]) < 2e-14
    differences = []
    for state in A:
        prob = lambda law: sum(b == state for b in law)/len(law)
        d = prob(A)-prob(B)
        assert d == (-1)**(3-sum(state))/8
        differences.append(d)
    print("pair moments and motif intensities agree; A-B probabilities", differences)
    for q in (1e-4,5e-5,2.5e-5):
        laws = []
        for law in (A,B):
            moments = [sum(cmath.exp(1j*q*cos(j*pi/64)*z) for z in positions(b,True))
                       for j in range(128) for b in law]
            m = avg(moments)
            laws.append(avg([abs(x-m)**2 for x in moments])/3)
        assert abs(laws[0]-laws[1]) < 1e-18
        print(f"hyperuniform q={q:.2e}  diffuse S={laws[0]:.10e}  S/q^2={laws[0]/q**2:.5f}")


def tensor_action(delta, vector, k):
    r = sqrt(sum(x*x for x in delta))
    n = [x/r for x in delta]
    dot = sum(x*y for x,y in zip(n,vector))
    kr = k*r
    prop = cmath.exp(1j*kr)/r**3
    return tuple(prop*((1-1j*kr)*(3*x*dot-y)+kr**2*(y-x*dot)) for x,y in zip(n,vector))


def dot(a,b):
    return sum(u.conjugate()*v for u,v in zip(a,b))


def subtract(a,b):
    return tuple(u-v for u,v in zip(a,b))


def radical_inverse(n,base):
    value, denom = 0.,float(base)
    while n:
        n,rest = divmod(n,base)
        value += rest/denom
        denom *= base
    return value


def cap_offset(i, bases, radius):
    r = radius*radical_inverse(i,bases[0])**(1/3)
    z = radical_inverse(i,bases[1])
    angle = 2*pi*radical_inverse(i,bases[2])
    h = sqrt(1-z*z)
    return r*h*cos(angle),r*h*sin(angle),r*z


def ordered_sum(sites,offsets,phi,k,angle,c,mirror_depth=None,tm=True):
    direction = (sin(angle),0.,-cos(angle))
    e = (cos(angle)/sqrt(2),1j/sqrt(2),sin(angle)/sqrt(2))
    if mirror_depth is not None:
        e = (cos(angle),0.,sin(angle)) if tm else (0.,1.,0.)
    loc = [(s*cos(phi)+d[0],s*sin(phi)+d[1],d[2]) for s,d in zip(sites,offsets)]
    inc = [tuple(x*cmath.exp(1j*k*sum(u*v for u,v in zip(direction,pos))) for x in e)
           for pos in loc]

    def reflect_vector(vec):
        return (-vec[0],-vec[1],vec[2])

    def evaluate(i,j,vec):
        direct = tensor_action(subtract(loc[i],loc[j]),vec,k)
        if mirror_depth is None:
            return direct
        mirrored = (loc[j][0],loc[j][1],-2*mirror_depth-loc[j][2])
        image = tensor_action(subtract(loc[i],mirrored),reflect_vector(vec),k)
        return tuple(v+w for v,w in zip(direct,image))

    if mirror_depth is not None:
        for i,pos in enumerate(loc):
            ph = k*(sin(angle)*pos[0]+cos(angle)*(pos[2]+2*mirror_depth))
            inc[i] = tuple(v+cmath.exp(1j*ph)*w for v,w in zip(inc[i],reflect_vector(e)))
    once = {(i,j): evaluate(i,j,inc[j]) for i,j in permutations(range(3),2)}
    star = chain = 0j
    for i,j,l in permutations(range(3)):
        star += dot(once[i,j],once[i,l])
        chain += dot(inc[i],evaluate(i,j,once[j,l]))
    return (abs(c)**2*star.real+2*(c*c*chain).real),chain.real


def integrals():
    zero = [(0.,0.,0.)]*3
    coefficient = ordered_sum(NEAR,zero,0.,0,0,1+1j)[0]/8
    print(f"static normal coefficient {coefficient:.12f}, exact 25/16")
    assert abs(coefficient-25/16)<2e-15
    for freq,angle,k0,hyper in [(0.99,0.,0.005,False),(1.01,0.73,0.005,False),
                                  (1.,0.6,0.0001,True)]:
        c = 2/(2-freq**2-1j*freq)
        count = 192
        material = channel = 0.
        for n in range(1,count+1):
            offsets = [cap_offset(n, primes, CAP) for primes in
                       [(2,3,5),(7,11,13),(17,19,23)]]
            phi = 2*pi*radical_inverse(n,29)
            for bits in (A if hyper else [(1,1,1)]):
                coords = positions(bits,True)
                w = (-1)**(3-sum(bits))/(8*count)
                absorption,forward = ordered_sum(coords,offsets,phi,k0*freq,angle,c)
                material += w*absorption
                channel += w*forward
        print(f"finite caps, hyper={int(hyper)}, u={freq}, angle={angle:.2f}"
              f"  cubic absorption {material:.9f}  real forward chain {channel:.9f}")
        assert material > .25 and channel > .25


def mirror_checks():
    k0 = .005
    depth = pi/(2*k0)
    angle = pi/18
    min_field = 4*min(sin(pi*.99*cos(angle)/2)**2,sin(pi*1.01/2)**2)*cos(angle)**2
    h = 1.01*k0
    v = 1-2*CAP
    image = 2/(2*depth)**3+2*h*h/(2*depth)
    kp = 24*CAP/v**4+2*h*h/v + image
    gf = 2/(49-2*CAP)**3+2*h*h/(49-2*CAP)
    err = 4*(4+kp)*kp+16*2*h*(1+CAP)
    far = 7*6*3*2.1*4*(gf+image)*(2+kp)
    lower = 2.5*1.74*3.86-6*3*2.1*err-far
    assert min_field>3.86 and lower>8
    print(f"PEC certified: |E_center|^2 >= {lower6(min_field):.6f}, image <= {image:.3e},"
          f" signed hyperuniform absorption >= {lower6(lower/8):.6f}")
    h_oct = k0
    im_oct = 2/(2*depth)**3+2*h_oct*h_oct/(2*depth)
    kp_oct = 24*CAP/v**4+2*h_oct*h_oct/v+im_oct
    far_oct = 2/(49-2*CAP)**3+2*h_oct*h_oct/(49-2*CAP)+im_oct
    field_oct = 4*sin(pi*cos(angle)/4)**2*cos(angle)**2
    err_oct = 4*(4+kp_oct)*kp_oct+32*h_oct*(1+CAP)
    lo_oct = (5*field_oct - 36*err_oct - 7*36*4*far_oct*(2+kp_oct))/8
    print(f"PEC entire octave: |E_center|^2 >= {lower6(field_oct):.6f}, signed absorption >= {lower6(lo_oct):.6f}")
    assert lo_oct>.2820
    for tm,freq in [(False,.99),(True,1.01),(True,.5)]:
        total = 0.
        count = 128
        c = 2/(2-freq**2-1j*freq)
        for n in range(1,count+1):
            offsets = [cap_offset(n, primes, CAP) for primes in
                       [(2,3,5),(7,11,13),(17,19,23)]]
            for bits in A:
                coords = positions(bits,True)
                w = (-1)**(3-sum(bits))/(8*count)
                absorption,_ = ordered_sum(coords,offsets,2*pi*radical_inverse(n,29),
                                           k0*freq,angle,c,depth,tm)
                total += w*absorption
        print(f"PEC finite caps, {'TM' if tm else 'TE'}, u={freq}, angle 10 deg:"
              f" signed cubic absorption {total:.9f}")
        assert total>(lower/8 if freq>=.99 else lo_oct)


def bounds():
    h = 1.01*0.005
    v = 1-2*CAP
    eta = 24*CAP/v**4+2*h*h/v
    err = (4+eta)*eta+(2+eta)**2*h*(2+2*CAP)
    gf = 2/(49-2*CAP)**3+2*h*h/(49-2*CAP)
    lower_a = 2.5*1.74-6*3*2.1*err
    far = 7*6*3*2.1*gf*(2+eta)
    lower_f = 2.5-6*err-42*gf*(2+eta)
    amin,amax = 2-1.01**2,2-0.99**2
    lorentz_low = 4*(3*amin**2-1.01**2)/(amax**2+1.01**2)**2
    lorentz_high = 4/(amin**2+0.99**2)
    assert lorentz_low>1.74 and lorentz_high<2.1
    print(f"uniform film band: Lorentz weight >= {lower6(lorentz_low):.6f}, |c|^2 <= {upper6(lorentz_high):.6f}")
    print(f"near sum >= {lower6(lower_a):.6f}, seven far triples <= {upper6(far):.6f}, "
          f"signed absorption >= {lower6((lower_a-far)/8):.6f}, forward >= {lower6(lower_f/8):.6f}")
    assert lower_a>2.4 and far<.011 and lower_a-far>2 and lower_f>2
    # Finite disk, strictly include centers within 249 of center. H and volume enclose film.
    r,d,cell,k0 = 400.,1.,500.,0.0001
    centers = pi*249**2/cell**2
    volume = 2*pi*CAP**3/3
    unit = volume**3/(4*pi)**2
    domain_volume = pi*r*r*(d+CAP)
    diameter = 2*r+d+CAP
    Bop = sqrt(2.1)*(1+(1.01*k0*diameter)**2)
    sufficient = min(1/(2*Bop),centers*unit/(128*domain_volume*Bop**3))
    print(f"hyperuniform disk example: expected centers {centers:.9f}, "
          f"sufficient 0 < t < {sufficient:.6e}")
    assert sufficient>0


if __name__ == "__main__":
    check_motifs()
    bounds()
    integrals()
    mirror_checks()
    print("All checks passed.")
