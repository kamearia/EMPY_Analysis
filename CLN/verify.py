import os, json, re, types, sys, math
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
root = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.join(root, 'Analytic'))
shown = []
if 'IPython' not in sys.modules:
    ipy = types.ModuleType('IPython'); disp = types.ModuleType('IPython.display')
    disp.display = lambda *a, **k: shown.extend(a)
    disp.Markdown = lambda x: x; disp.Math = lambda x: x; disp.HTML = lambda x: x
    ipy.display = disp; ipy.get_ipython = lambda: None
    ipy.version_info = (8, 24, 0, '')
    sys.modules['IPython'] = ipy; sys.modules['IPython.display'] = disp
def run_nb(path, g, cells=None):
    nb = json.load(open(path, encoding='utf-8'))
    for idx, c in enumerate(nb['cells']):
        if c['cell_type'] != 'code' or (cells is not None and idx not in cells):
            continue
        lines = []
        for line in ''.join(c['source']).splitlines():
            if line.strip().startswith('%run'):
                m = re.search(r"'([^']+\.ipynb)'", line)
                ind = line[:len(line)-len(line.lstrip())]
                lines.append(ind + "run_nb(os.path.join(CLN_ROOT,%r),globals())" % m.group(1))
            else:
                lines.append(line)
        exec('\n'.join(lines), g)
ns = {'run_nb': run_nb, '__name__': '__main__'}
run_nb('CLN_Plane.ipynb', ns, cells={1, 2, 3, 5})
run_nb('CLN_Cylinder.ipynb', ns, cells={0, 2, 4, 5})
run_nb('CLN_Cylinder_Hn.ipynb', ns, cells={0, 2, 9})
run_nb('CLN_Sphere.ipynb', ns, cells={0, 4, 8})
# %run 実行時も display 出力を shown に捕捉する
ns['display'] = lambda *a, **k: shown.extend(a)
ns['Markdown'] = lambda x: x; ns['Math'] = lambda x: x; ns['HTML'] = lambda x: x
sp = ns['sp']; s0 = 2*math.pi*1e5

def num(cln, v):
    return float(sp.N(sp.sympify(v).subs(cln.subs_parameters)
                      .subs(sp.pi, sp.Float(sp.pi, 15))))
def zval(cln, Z, sval):
    if not isinstance(Z, sp.Basic):
        return complex(Z)
    return complex(sp.N(Z.subs(cln.s, sval).subs(cln.subs_parameters)
                        .subs(sp.pi, sp.Float(sp.pi, 15))))
def exact_z(cln, sval):
    Z = cln.get_exact_Z_symbolic()
    return float(sp.N(Z.subs(cln.s, sval).subs(cln.subs_parameters)
                      .subs(sp.pi, sp.Float(sp.pi, 15))))
def circuit_z(s, R, L, ltype, cauer, k):
    # stage k で打ち切った回路形の Z (末段直列なら短絡、並列なら開放)
    R = {n: float(v) for n, v in R.items() if n <= k}
    L = {n: float(v) for n, v in L.items() if n <= k}
    if cauer == 'I':
        if k in R:
            z = R[k]*(1-s/s0) if ltype == 'Type1' else R[k]
        else:
            z = s*L[k] if ltype == 'Type1' else s*L[k]/(1-s/s0)
        for n in range(k-1, -1, -1):
            if n in R:
                branch = R[n]*(1-s/s0) if ltype == 'Type1' else R[n]
                z = 1/(1/branch + 1/z)
            else:
                branch = s*L[n] if ltype == 'Type1' else s*L[n]/(1-s/s0)
                z = branch + z
        return z
    # Cauer II / 通常
    if k in R:
        z = R[k]/(1-s0/s) if ltype == 'Type1' else R[k]
    else:
        z = s*L[k] if ltype != 'Type2' else (s-s0)*L[k]
    for n in range(k-1, -1, -1):
        if n in R:
            branch = R[n]/(1-s0/s) if ltype == 'Type1' else R[n]
            z = branch + z
        else:
            branch = s*L[n] if ltype != 'Type2' else (s-s0)*L[n]
            z = 1/(1/branch + 1/z)
    return z
def surf(cln, field):
    a = cln.default_a
    return float(sp.N(sp.sympify(field).subs(cln.x, a).subs(cln.a, a)
                      .subs(cln.subs_parameters).subs(sp.pi, sp.Float(sp.pi, 15))))
def field_at(cln, field, xi):
    a = cln.default_a
    return float(sp.N(sp.sympify(field).subs(cln.x, xi*a).subs(cln.a, a)
                      .subs(cln.subs_parameters).subs(sp.pi, sp.Float(sp.pi, 15))))

results = {}
count = 0
for shape, cls in [('plane', ns['CLN_s0_Plane']),
                   ('cylinder', ns['CLN_s0_Cylinder'])]:
    for mode in ['E', 'H']:
        for var in ['A', 'T', 'E_H']:
            # 通常
            cln = cls(mode=mode, variable=var)
            R, L, E, H, Z = cln.buildCLN(nmax=8); count += 1
            assert cln.Cauer is None and cln.z_form == 'ordinary'
            assert all(num(cln, v) > 0 for v in list(R.values())+list(L.values()))
            results[(shape, mode, var, None, None)] = (cln, R, L, E, H, Z)
            for ltype in ['Type1', 'Type2']:
                for cauer in ['I', 'II']:
                    cln = cls(mode=mode, variable=var)
                    R, L, E, H, Z = cln.buildCLN(ltype, s0, nmax=8, Cauer=cauer)
                    count += 1
                    assert cln.Cauer == cauer, (shape, mode, var, ltype, cauer, cln.Cauer)
                    assert cln.z_form == f"{ltype.lower()}_cauer{1 if cauer=='I' else 2}"
                    assert all(float(v) > 0 for v in list(R.values())+list(L.values())), \
                        (shape, mode, var, ltype, cauer, R, L)
                    # Z 表現 = 回路形 (s=s0 を除く), Z(s0) は極限値
                    for ratio in [0.1, 0.5, 2.0, 10.0]:
                        zz = zval(cln, Z, ratio*s0).real
                        zc = circuit_z(ratio*s0, R, L, ltype, cauer, 8)
                        assert abs(zz-zc)/abs(zc) < 1e-10, (shape, mode, var, ltype, cauer, ratio, zz, zc)
                    z_s0 = s0*L[0] if ltype == 'Type1' else R[0]
                    assert abs(z_s0 - exact_z(cln, s0))/exact_z(cln, s0) < 1e-6, \
                        (shape, mode, ltype, cauer, z_s0, exact_z(cln, s0))
                    # 表面規格化: E段 E(a)=1、H段 H(a)=1
                    for n, f in E.items():
                        assert abs(surf(cln, f)-1) < 1e-6, (shape, mode, var, ltype, cauer, 'E', n, surf(cln, f))
                    for n, f in H.items():
                        assert abs(surf(cln, f)-1) < 1e-6, (shape, mode, var, ltype, cauer, 'H', n, surf(cln, f))
                    results[(shape, mode, var, ltype, cauer)] = (cln, R, L, E, H, Z)
            # 既定挙動
            for ltype in ['Type1', 'Type2']:
                cln = cls(mode=mode, variable=var)
                R, L, E, H, Z = cln.buildCLN(ltype, s0, nmax=8); count += 1
                expect = 'I' if (ltype == 'Type1' and mode == 'H') else 'II'
                assert cln.Cauer == expect, (shape, mode, var, ltype, cln.Cauer, expect)
                _, R0, L0, _, _, _ = results[(shape, mode, var, ltype, expect)]
                for d, d0 in [(R, R0), (L, L0)]:
                    for k in d0:
                        assert abs(float(d[k])-float(d0[k]))/float(d0[k]) < 1e-9
            cln = cls(mode=mode, variable=var)
            R, L, E, H, Z = cln.buildCLN(s0, nmax=8); count += 1
            assert cln.Ltype == ('Type1' if mode == 'H' else 'Type2')
            assert cln.Cauer == ('I' if mode == 'H' else 'II')
    # A/T/E_H 一致
    for mode in ['E', 'H']:
        for ltype in ['Type1', 'Type2']:
            for cauer in ['I', 'II']:
                base = results[(shape, mode, 'A', ltype, cauer)]
                for var in ['T', 'E_H']:
                    other = results[(shape, mode, var, ltype, cauer)]
                    for d0, d in [(base[1], other[1]), (base[2], other[2])]:
                        for k in d0:
                            assert abs(float(d[k])-float(d0[k]))/float(d0[k]) < 1e-8, \
                                (shape, mode, var, ltype, cauer, k, d[k], d0[k])
print('build combos OK:', count)

# 既知値
checks = [
    (('plane', 'E', 'A', 'Type1', 'I'), 'L', 0, 1.4142e-9),
    (('plane', 'E', 'A', 'Type1', 'I'), 'R', 1, 4.4429e-4),
    (('plane', 'E', 'A', 'Type1', 'I'), 'L', 2, 2.8285e-9),
    (('plane', 'E', 'A', 'Type1', 'II'), 'R', 1, 1.7772e-3),
    (('plane', 'E', 'A', 'Type1', 'II'), 'L', 2, 7.0711e-10),
    (('plane', 'E', 'A', 'Type2', 'I'), 'R', 0, 8.88577e-4),
    (('plane', 'E', 'A', 'Type2', 'I'), 'L', 1, 2.82843e-9),
    (('plane', 'E', 'A', 'Type2', 'I'), 'R', 2, 4.44294e-4),
    (('plane', 'H', 'A', 'Type1', 'I'), 'L', 0, 1.4142135082e-9),
    (('plane', 'H', 'A', 'Type1', 'I'), 'R', 1, 4.4428797458e-4),
    (('plane', 'H', 'A', 'Type1', 'I'), 'L', 2, 2.8283908991e-9),
    (('cylinder', 'H', 'A', 'Type1', 'I'), 'L', 0, 1.3320856194e-9),
    (('cylinder', 'H', 'A', 'Type1', 'I'), 'R', 1, 3.9176036461e-4),
]
for key, which, n, expect in checks:
    d = results[key][1] if which == 'R' else results[key][2]
    assert abs(float(d[n])-expect)/expect < 2e-4, (key, which, n, d[n], expect)
    print('known', key, which, n, float(d[n]))

# Hモード重点: 表 + 固有関数一致 + 偶数/奇数 nmax
for shape, cls in [('plane', ns['CLN_s0_Plane']),
                   ('cylinder', ns['CLN_s0_Cylinder'])]:
    for ltype in ['Type1', 'Type2']:
        for cauer in ['I', 'II']:
            cln, R, L, E, H, Z = results[(shape, 'H', 'A', ltype, cauer)]
            print(f"H {shape} {ltype} Cauer {cauer}: "
                  f"R={ {k: float(f'{float(v):.6e}') for k, v in sorted(R.items())} } "
                  f"L={ {k: float(f'{float(v):.6e}') for k, v in sorted(L.items())} }")
        # 固有関数 I vs II (A法)
        c1 = results[(shape, 'H', 'A', ltype, 'I')]
        c2 = results[(shape, 'H', 'A', ltype, 'II')]
        maxdiff = 0.0
        for fields1, fields2 in [(c1[3], c2[3]), (c1[4], c2[4])]:
            assert set(fields1) == set(fields2)
            for n in fields1:
                for xi in [0.0, 0.25, 0.5, 0.75, 1.0]:
                    d = abs(field_at(c1[0], fields1[n], xi)
                            - field_at(c2[0], fields2[n], xi))
                    maxdiff = max(maxdiff, d)
        print(f"H {shape} {ltype} eigenfunction I-II maxdiff {maxdiff:.3e}")
        assert maxdiff < 1e-6, (shape, ltype, maxdiff)
        # 偶数 nmax 一致 / 奇数不一致
        for nmax in [0, 1, 2, 5, 7, 8]:
            zs = {}
            for cauer in ['I', 'II']:
                cln = cls(mode='H', variable='A')
                R, L, E, H, Z = cln.buildCLN(ltype, s0, nmax=nmax, Cauer=cauer)
                zs[cauer] = {ratio: circuit_z(ratio*s0, R, L, ltype, cauer, nmax)
                             for ratio in [0.5, 2.0]}
                # n=nmax 打ち切り = 全ラダー Z 表現
                for ratio in [0.5, 2.0]:
                    zz = zval(cln, Z, ratio*s0).real
                    assert abs(zz-zs[cauer][ratio])/abs(zz) < 1e-10
            for ratio in [0.5, 2.0]:
                rel = abs(zs['I'][ratio]-zs['II'][ratio])/abs(zs['II'][ratio])
                print(f"H {shape} {ltype} nmax={nmax} s/s0={ratio} "
                      f"Z_I={zs['I'][ratio]:.10e} Z_II={zs['II'][ratio]:.10e} rel={rel:.3e}")
                if nmax % 2 == 0:
                    assert rel < 1e-9, (shape, ltype, nmax, ratio, rel)
                else:
                    assert rel > 1e-6, (shape, ltype, nmax, ratio, rel)

# Eモード固有関数 I vs II (既存結果で確認)
for shape in ['plane', 'cylinder']:
    for ltype in ['Type1', 'Type2']:
        c1 = results[(shape, 'E', 'A', ltype, 'I')]
        c2 = results[(shape, 'E', 'A', ltype, 'II')]
        maxdiff = 0.0
        for fields1, fields2 in [(c1[3], c2[3]), (c1[4], c2[4])]:
            for n in fields1:
                for xi in [0.0, 0.5, 1.0]:
                    maxdiff = max(maxdiff, abs(field_at(c1[0], fields1[n], xi)
                                               - field_at(c2[0], fields2[n], xi)))
        print(f"E {shape} {ltype} eigenfunction I-II maxdiff {maxdiff:.3e}")
        assert maxdiff < 1e-6, (shape, ltype, maxdiff)

# Hモード挟み込み: 平面 Type1/Type2、連続打ち切り
for ltype in ['Type1', 'Type2']:
    cln0 = results[('plane', 'H', 'A', ltype, 'I')][0]
    for cauer in ['I', 'II']:
        cln, R, L, E, H, Z = results[('plane', 'H', 'A', ltype, cauer)]
        for ratio in [0.5, 2.0]:
            s = ratio*s0; ze = exact_z(cln0, s)
            signs = []
            for k in range(9):
                zk = circuit_z(s, R, L, ltype, cauer, k)
                signs.append(1 if zk > ze else -1)
            pairs = sum(1 for k in range(8) if signs[k] != signs[k+1])
            print(f"H plane {ltype} Cauer {cauer} s/s0={ratio} "
                  f"bracket pairs {pairs}/8 signs={signs}")
            if (cauer == 'I') == (ratio < 1):
                assert pairs == 8
            else:
                assert pairs == 0

# display / plot 後続: 全4形式 x E/H x 平面・円柱 (A法) + H は全 variable で displayZ
for shape in ['plane', 'cylinder']:
    for mode in ['E', 'H']:
        for ltype in ['Type1', 'Type2']:
            for cauer in ['I', 'II']:
                cln, R, L, E, H, Z = results[(shape, mode, 'A', ltype, cauer)]
                shown.clear(); cln.displayParameters()
                assert any(f'Cauer {cauer}' in str(x) for x in shown), shown
                shown.clear(); cln.displayZ(Z)
                latex = [x for x in shown if isinstance(x, str) and 'Z_{\\text{CLN}}' in x]
                assert latex, (shape, mode, ltype, cauer, shown)
                if cauer == 'I':
                    assert '1-\\frac{s}{s_0}' in latex[-1], latex[-1]
                cln.displayE(E); cln.displayH(H)
                cln.plot_EH(); plt.close('all')
                cln.draw_causer_circuit(); plt.close('all')
                cln.plot_Z(Z, f0_list=[]); plt.close('all')
                cln.plot_Z_stages(freq_list=np.array([1e3, 1e4, 1e5, 1e6])); plt.close('all')
                cln.plot_Z_real(Z, s_list=np.array([0.1*s0, 0.5*s0, 2*s0, 10*s0])); plt.close('all')
                print('followers OK', shape, mode, ltype, 'Cauer', cauer)
# plot_Z の f0 比較線が Cauer を引き継ぐこと (H 平面 Type1 I / Type2 I)
for ltype in ['Type1', 'Type2']:
    cln, R, L, E, H, Z = results[('plane', 'H', 'A', ltype, 'I')]
    cln.plot_Z(Z, f0_list=[1e5]); plt.close('all')
    print('plot_Z f0 compare OK H plane', ltype, 'Cauer I')
# 通常の後続
cln, R, L, E, H, Z = results[('plane', 'H', 'A', None, None)]
shown.clear(); cln.displayParameters(); cln.displayZ(Z)
cln.draw_causer_circuit(); plt.close('all')
cln.plot_Z_stages(freq_list=np.array([1e3, 1e5])); plt.close('all')
cln.plot_Z_real(Z, s_list=np.array([1e3, 1e5])); plt.close('all')
print('followers OK ordinary H plane')

# Hn / 球: Cauer II は従来どおり、Cauer I は明示エラー、既定 Type1 H は II
for shape, cls, kw in [('hn', ns['CLN_s0_Cylinder_Hn'], dict(n_theta=1)),
                       ('sphere', ns['CLN_s0_Sphere'], dict(n_sph=1))]:
    for ltype in ['Type1', 'Type2']:
        cln = cls(mode='H', variable='A', **kw)
        R, L, E, H, Z = cln.buildCLN(ltype, 2*math.pi*100, nmax=8, Cauer='II')
        assert cln.Cauer == 'II'
        assert all(num(cln, v) > 0 for v in list(R.values())+list(L.values()))
        print(shape, 'H', ltype, 'Cauer II OK', cln.z_form)
        cln = cls(mode='H', variable='A', **kw)
        try:
            cln.buildCLN(ltype, 2*math.pi*100, nmax=8, Cauer='I')
            raise AssertionError((shape, ltype, 'Cauer I should error'))
        except NotImplementedError as e:
            print(shape, 'H', ltype, 'Cauer I error OK:', e)
    cln = cls(mode='H', variable='A', **kw)
    R, L, E, H, Z = cln.buildCLN('Type1', 2*math.pi*100, nmax=8)
    assert cln.Cauer == 'II', (shape, cln.Cauer)
    print(shape, 'H Type1 default Cauer II OK')

# エラー系
cln = ns['CLN_s0_Plane'](mode='H', variable='A')
for bad in [dict(Cauer='III'), dict(Cauer=1)]:
    try:
        cln.buildCLN('Type1', s0, nmax=8, **bad)
        raise AssertionError(bad)
    except ValueError as e:
        print('bad Cauer error OK:', e)
R, L, E, H, Z = cln.buildCLN(nmax=8, Cauer='I')  # s0=0 では無視
assert cln.Cauer is None and cln.z_form == 'ordinary'
print('ordinary Cauer ignored OK')
# wrapper
cln = ns['CLN_s0_Plane'](mode='H', variable='A')
R, L, E, H, Z = cln.buildCLN_Type1_H(s0, nmax=8)
assert cln.Cauer == 'I' and abs(R[1]-4.4428797458e-4)/4.4428797458e-4 < 1e-9
print('wrapper OK')
print('ALL OK')
