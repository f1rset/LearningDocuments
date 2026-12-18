"""Regenerate the model CSVs and graphs: python model.py (numpy, scipy, matplotlib)."""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import brentq
from scipy.special import wrightomega
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = Path(__file__).resolve().parent
colors = ['#155b92', '#c14b16', '#087664']


def save(n, filename, header, rows):
    with (base / f'work{n}' / filename).open('w', newline='', encoding='utf-8-sig') as f:
        table = csv.writer(f, delimiter=';')
        table.writerow(header.split(';'))
        for row in rows:
            table.writerow([f'{x:.7g}' if isinstance(x, (float, np.floating)) else x for x in row])


def figure(ylabels):
    fig, axes = plt.subplots(len(ylabels), 1, figsize=(9, 3.3*len(ylabels)), squeeze=False,
                             layout='constrained')
    for ax, label in zip(axes[:, 0], ylabels):
        ax.set_ylabel(label)
        ax.grid(alpha=.22, which='both')
    return fig, axes[:, 0]


def finish(fig, n, name):
    for ax in fig.axes:
        ax.legend(fontsize=9)
    fig.savefig(base / f'work{n}' / (name+'.png'), dpi=165)
    plt.close(fig)


def db(x):
    return 20*np.log10(abs(x))


# DC bias consistent with nominal resistors, not a fit to incompatible reported DC values.
beta, vt, rc, rl, rg = 500, .026, 1800, 109400, 5450
rb = 1/(1/56000+1/15000)
ie = (10*15/71-.67)/(510+rb/(beta+1))
ic = ie*beta/(beta+1)
gm, ro = ic/vt, 80/ic
ve, vc = 510*ie, 10-rc*ic
print("DC: IE, VE, VC, gm", ie, ve, vc, gm)
cases = ['Базова', 'Струм', 'Напруга']


def circuit(mode, f, r5=120, r6=68000, c4=2.2e-6):
    # Hybrid-pi nodes: IN, base, emitter, bypass, collector, OUT. AC ground = -1.
    s = 2j*np.pi*f
    y = np.zeros((6, 6), complex)

    def branch(a, b, g):
        y[a, a] += g
        if b >= 0:
            y[b, b] += g
            y[a, b] -= g
            y[b, a] -= g

    branch(0, 1, s*10e-6)
    branch(1, -1, 1/rb)
    branch(1, 2, gm/beta+s*65e-12)
    branch(1, 4, s*4e-12)
    branch(2, 4, 1/ro)
    branch(4, -1, 1/rc)
    branch(4, 5, s*10e-6)
    branch(5, -1, s*15e-12)
    y[4, 1] += gm
    y[4, 2] -= gm
    y[2, 1] -= gm
    y[2, 2] += gm
    if mode == 1:
        branch(2, 3, 1/r5)
        branch(3, -1, 1/(510-r5)+s*100e-6)
    else:
        branch(2, -1, 1/510+s*100e-6)
        y[3, 3] = 1  # unused node
    if mode == 2:
        branch(1, 4, 1/(r6+1/(s*c4)))
    # Generator set to zero for Zout; disconnect RL.
    unit = np.eye(6)
    y[0, 0] += 1/rg
    zout = np.linalg.solve(y, unit[5])[5]
    y[0, 0] -= 1/rg
    y[5, 5] += 1/rl
    u = np.linalg.solve(y, unit[0])
    return u[5]/u[0], u[0], zout, u[5]/(rg+u[0])


def amplitude(mode, vpp):
    # Quasi-static 1 kHz approximation at imposed IN. Logarithmic current equation
    # vt*ln(i/ie) + r*(i-ie) = v. Hard bounds for cutoff/saturation.
    r = 120 if mode == 1 else 0
    rf = 68000 if mode == 2 else np.inf
    load = 1/(1/rc+1/rl+1/rf)
    v = .5*vpp*np.sin(2*np.pi*np.arange(2048)/2048)
    if r:
        k = r*ie/vt
        i = vt/r*wrightomega(np.log(k)+k+v/vt)
    else:
        i = ie*np.exp(v/vt)
    alpha = beta/(beta+1)
    di = np.minimum(i-ie, (vc-ve-.2+load*v/rf)/(alpha*load+r))
    out = load*(v/rf-alpha*di)
    spectrum = abs(np.fft.rfft(out))
    return np.ptp(out), 100*np.linalg.norm(spectrum[2:])/spectrum[1]


freqs = [10,20,50,100,200,500,1000,2000,5000,10000,20000,50000,100000,200000,500000]
fig, (ax, src) = figure(['G від IN, дБ', 'G від генератора, дБ'])
ampfig, amps = figure(['Вихід, В pp']*3)
ac, curves, summary = [], [], []
for m, label in enumerate(cases):
    h, zi, zo, hs = circuit(m, 1000)
    row = [label, abs(h), abs(zi), abs(zo), abs(hs)]
    for j, axis in [(0, ax), (3, src)]:
        def residual(f):
            return abs(circuit(m, f)[j])-abs(circuit(m, 1000)[j])/np.sqrt(2)
        lo = brentq(residual, .0001, 1000)
        hi = brentq(residual, 1000, 1e10)
        row.extend([lo, hi, hi-lo])
        f = np.geomspace(.05, 1e8, 650)
        axis.semilogx(f, db(np.array([circuit(m, x)[j] for x in f])), label=label, color=colors[m])
        axis.set_xlabel('Частота, Гц')
    summary.append(row)
    print(row)
    for f in sorted(set(freqs+[row[5], row[6], row[8], row[9]])):
        g, _, _, gs = circuit(m, f)
        ac.append([label, f, .001, abs(g)*.001, abs(g), db(g), abs(gs), db(gs)])
    values = [.001,.002,.005,.01,.02,.04,.06,.08,.10625,.15,.2] if m != 1 else [.01,.05,.1,.10625,.2,.3,.4,.5,.6,.7,.8,1]
    for x in values:
        v, thd = amplitude(m, x)
        curves.append([label, x, v, v/x, thd])
    axis = amps[m]
    axis.plot(values, [amplitude(m,x)[0] for x in values], '.-', label=label+' · модель', color=colors[m])
    axis.set_xlabel('Вхід IN, В pp')
    if m != 2:
        axis.scatter([.10625], [1.68625 if m == 0 else .875], color='black', label='Звіт, табл. 1')
save(2, 'summary.csv', 'Модель;G_IN;Zin_Ом;Zout_Ом;G_gen;fL_IN;fH_IN;B_IN;fL_gen;fH_gen;B_gen', summary)
save(2, 'protocol.csv', 'Модель;Гц;IN_Vpp;OUT_Vpp;G_IN;дБ_IN;G_gen;дБ_gen', ac)
save(2, 'amplitude.csv', 'Модель;IN_Vpp;OUT_Vpp;G;THD_%', curves)
finish(fig, 2, 'frequency')
finish(ampfig, 2, 'amplitude')
for r5 in (100,150):
    print("R5", r5, abs(circuit(1,1000,r5=r5)[0]))
for r6 in (47000,100000):
    print("R6",r6,abs(circuit(2,1000,r6=r6)[3]))


# LR3: recorded points + bounded swing scenario, not a TL082 macromodel.
inputs = [.10,.21,.31,.42,.53,.63,.75,.84,.95,1.06,2.12,3.18]
outputs = [.20,.41,.61,.81,1.02,1.23,1.44,1.65,1.83,2.04,4.09,6.18]
slope = np.dot(inputs,outputs)/np.dot(inputs,inputs)
print('slope', slope)
fig, (ax,) = figure(['Вихід, В pp'])
ax.set_xlabel('Вхід, В pp')
rows = [['Звіт, табл. 4', x,y,y/x] for x,y in zip(inputs,outputs)]
ax.scatter(inputs,outputs,label='Виміри',color='black',zorder=4)
grid = np.array([0,1,2,3,4,5,6,7,8,8.5,9,9.5,10,11])
for limit, color in zip([8,8.5,9], colors):
    y = np.minimum(slope*grid, 2*limit)
    ax.plot(grid,y,label=f'Модель ±{limit} В',color=color)
    rows.extend([[f'Модель ±{limit} В',x,v,v/x] for x,v in zip(grid[1:],y[1:])])
save(3,'protocol.csv','Джерело;IN_Vpp;OUT_Vpp;G',rows)
finish(fig,3,'amplitude')

# LR4: closed-form frequency responses using actual nominal values from table 1.
f0 = 1/(2*np.pi*.001)
k = 1.47
q = 1/(3-k)


def filters(f):
    p = 1j*f/f0
    return np.array([1/(1+p), p/(1+p), k/(1+p/q+p*p)])


fc = brentq(lambda f: abs(filters(f)[2])-k/np.sqrt(2), 1, 1000)
print("fc",fc,"Q",q,"1k",abs(filters(1000)))
fig,(ax,phase) = figure(['Передача, дБ', 'Фаза, градуси'])
f = np.geomspace(1,20000,600)
rows = []
for m, name in enumerate(['ФНЧ-1','ФВЧ-1','Саллена–Кея']):
    a = filters(f)[m]
    ax.semilogx(f,db(a),color=colors[m],label=name)
    phase.semilogx(f,np.angle(a,deg=True),color=colors[m],label=name)
    cut = fc if m == 2 else f0
    g = filters(cut)[m]
    ax.scatter(cut, db(g),color=colors[m])
    phase.scatter(cut,np.angle(g,deg=True),color=colors[m])
    ff = set([10,20,50,80,100,125,146,160,200,250,320,500,1000,2000,f0])
    ff.update(cut*x for x in [.01,.1,.2,.5,1,2,5,10,100])
    for x in sorted(ff):
        h = filters(x)[m]
        phi = np.angle(h,deg=True)
        rows.append([name,x,.2,.2*abs(h),abs(h),db(h),phi,-phi*1e6/(360*x)])
    fa = cut*(.01 if m==1 else 10)
    print(name,'slope',db(filters(fa*10)[m]/filters(fa)[m]))
for axis in (ax,phase):
    axis.set_xlabel('Частота, Гц')
ax.scatter(1000,db(31.25/203.1),color='black',marker='x',label='Звіт · ФНЧ-1')
ax.scatter(1000,db(200/203.1),color='black',marker='+',label='Оцінка · ФВЧ-1')
save(4,'protocol.csv','Модель;Гц;IN_Vpp;OUT_Vpp;G;дБ;Фаза_град;Затримка_мкс',rows)
finish(fig,4,'frequency')
x = [1,2,4,6,8,10,12,14,16,18,20]
y = [1.04,2.08,4.16,6.24,8.32,10.39,12.47,14.55,16.63,16.93,16.95]
fig,(ax,) = figure(['Вихід, В pp'])
ax.plot(x,np.array(x)*abs(filters(146)[2]),'--',label='Лінійна модель')
ax.plot(x,y,'o-',label='Модель TL072 зі звіту, табл. 8',color=colors[1])
ax.set_xlabel('Вхід, В pp')
finish(fig,4,'amplitude')
save(4,'amplitude.csv','Джерело;IN_Vpp;OUT_Vpp;THD_%',
     [['Модель зі звіту, табл. 8',a,b,t] for a,b,t in zip(x,y,[0]*9+[3.4,6.9])])


# Phasor reconstruction at 1 kHz. Input kept small and identical at the IN terminal.
fig, axes = figure(['Напруга, мВ']*3)
t = np.linspace(0, .002, 401)
phasor = .0005*np.exp(2j*np.pi*1000*t)
for m, ax in enumerate(axes):
    h = circuit(m,1000)[0]
    ax.plot(t*1e3, (h*phasor).imag*1e3, label=cases[m]+' · OUT',color=colors[m])
    ax.plot(t*1e3, phasor.imag*1e3*abs(h),'--',label=f'IN × {abs(h):.1f}',color='#555555')
    ax.set_xlabel('Час, мс')
finish(fig,2,'waves')

