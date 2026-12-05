from netgen.occ import *
from ngsolve import *
import math

# ===== 低周波 CLN 用のモデルクラス =====
# Meshed_Model: 共通親クラス (パラメータ初期化は旧 Hiptmair_Problem からコピー,
#   jomega=False に固定)
# Cylinder_Model / Sphere_Model: Meshed_Model の派生
# Sphere_One_eighth_Model: Sphere_Model の派生 (第一象限の八分球)

# --- 共通親クラス ---
class Meshed_Model():
    c = 299792458.
    mu = 4*math.pi*1e-7
    eps = 1/(c*c*mu)

    def __init__(self, **kwargs):
        default_values = {"a": 0.01,
                          "b": 0.1,
                          "h": 0.02,
                          "sigma": 1.e6,
                          "jomega": True,
                          "SI": False,
                          "Darwin": False,
                          "Augumented": True,
                          "maxh": None
                          }
        default_values.update(kwargs)
        self.a = default_values["a"]
        self.b = default_values["b"]
        self.h = default_values["h"]
        self.sig = default_values["sigma"]
        self.jomega = default_values["jomega"]
        self.SI = default_values["SI"]
        self.Darwin = default_values["Darwin"]
        self.Augumented = default_values["Augumented"]
        # メッシュの全体 maxh (既定値は a/10)
        self.maxh = default_values["maxh"] \
            if default_values["maxh"] is not None else self.a / 10
        # 低周波 CLN 用: 静的ソルブに固定する
        self.jomega = False

    # --- 立体断面図 (切断面より片側の要素だけを残して描く) ---
    def plot_clip3d(self, axis=2, value=None, title='', elev=22, azim=-58, ax=None):
        if not hasattr(self, 'mesh'):
            self.Mesh()
        import numpy as np
        import matplotlib.pyplot as plt
        from collections import Counter
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection

        ngmesh = self.mesh.ngmesh
        pts = np.array([[p.p[0], p.p[1], p.p[2]] for p in ngmesh.Points()], float)
        tets = [[v.nr - 1 for v in el.vertices] for el in ngmesh.Elements3D()]
        if isinstance(axis, str):
            axis = {'x': 0, 'y': 1, 'z': 2}[axis]
        if value is None:
            value = 0.5 * (pts[:, axis].min() + pts[:, axis].max())
        cen = np.array([pts[t].mean(axis=0) for t in tets])
        kept = [t for t, c in zip(tets, cen) if c[axis] <= value]
        removed = [t for t, c in zip(tets, cen) if c[axis] > value]

        def faces_of(t):
            return [(t[0], t[1], t[2]), (t[0], t[1], t[3]),
                    (t[0], t[2], t[3]), (t[1], t[2], t[3])]

        cnt = Counter()
        for t in kept:
            for f in faces_of(t):
                cnt[tuple(sorted(f))] += 1
        removed_faces = {tuple(sorted(f)) for t in removed for f in faces_of(t)}
        bnd = [f for f, c in cnt.items() if c == 1]
        cut = [f for f in bnd if f in removed_faces]
        surf = [f for f in bnd if f not in removed_faces]

        def shaded(faces, rgb, alpha):
            # 面の法線と光源方向の内積で陰影づけ（主光源＋視点方向の光）
            P = np.array([pts[list(f)] for f in faces], float)
            n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
            ln = np.linalg.norm(n, axis=1)
            ln[ln == 0] = 1.0
            n = n / ln[:, None]
            light1 = np.array([-0.45, -0.55, 0.85])
            light1 = light1 / np.linalg.norm(light1)
            el, az = np.radians(elev), np.radians(azim)
            view = np.array([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az),
                             np.sin(el)])
            inten = 0.28 + 0.42 * np.abs(n @ light1) + 0.48 * np.abs(n @ view)
            inten = np.minimum(inten, 1.0)
            cols = np.array(rgb)[None, :] * inten[:, None]
            return np.hstack([cols, np.full((len(faces), 1), alpha)])

        own_fig = ax is None
        if own_fig:
            fig = plt.figure(figsize=(4.9, 4.2))
            ax = fig.add_subplot(111, projection='3d')
        if surf:
            ax.add_collection3d(Poly3DCollection(
                [pts[list(f)] for f in surf],
                facecolors=shaded(surf, (0.62, 0.72, 0.82), 0.9),
                edgecolors=shaded(surf, (0.30, 0.40, 0.52), 1.0), linewidths=1.0))
        if cut:
            ax.add_collection3d(Poly3DCollection(
                [pts[list(f)] for f in cut],
                facecolors=shaded(cut, (0.91, 0.53, 0.23), 1.0),
                edgecolor='#7a4416', linewidths=0.8))
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_zlim(lo[2], hi[2])
        ax.set_box_aspect(tuple(hi - lo))
        ax.view_init(elev=elev, azim=azim)
        ax.set_xlabel('x'); ax.set_ylabel('y'); ax.set_zlabel('z')
        if title:
            ax.set_title(title)
        if own_fig:
            fig.tight_layout()
            plt.show()
            return fig
        ax.tick_params(labelsize=6)
        return ax


# --- 円柱モデル (導体のみ, 境界面 conductorBND / in / out) ---
class Cylinder_Model(Meshed_Model):

    def Mesh(self,**kwargs):
        import netgen.meshing as ngmeshing
        default_values = {"curveOrder":3, "maxh": None, }
        default_values.update(kwargs)
        self.curveOrder=default_values["curveOrder"]
        h=self.h
        r=self.b
        a=self.a
        curveOrder=self.curveOrder
        maxh = default_values["maxh"] or self.maxh

        conductor = Cylinder((0,0,0), Z, r=0.01, h=h)
        conductor.faces.name="conductorBND"
        conductor.faces.Max(Z).name="out"
        conductor.faces.Min(Z).name="in"
        conductor.mat("sig")
        #conductor.maxh=a/10
        crosssection = conductor.faces.Max(Z).mass

        model=conductor
        geo =OCCGeometry(model)
        with TaskManager():
            mesh = Mesh(geo.GenerateMesh(maxh=maxh)).Curve(3)
        
        self.sigma = mesh.MaterialCF({ "sig" : self.sig }, default=0)
        self.mesh=mesh
        return model, mesh

    import numpy as np
    import matplotlib.pyplot as plt
    def plot_Dist(self, data, comp):
        mesh=self.mesh
        xmin=0.
        xmax=self.a
        ypos=0
        zpos=self.h/2
        # x軸（半径方向）のサンプリング点
        x_vals = np.linspace(xmin, xmax, 200)
        fig, (ax1) = plt.subplots(1, 1, figsize=(4, 3))
    
        # メッシュと固定座標の取得
        z_fixed = zpos
        y_fixed = ypos
    
        # --- 1. 電界 Ez のプロット (最大値 1 で規格化) ---
        if True:
            y_vals = []
            for x in x_vals:
                pnt = mesh(x, y_fixed, z_fixed)
                # E_dict[n] は CoefficientFunction と想定
                if comp==-1: val = data(pnt)  # 
                else: val = data(pnt)[comp]  #           
                y_vals.append(val)
            
            # リストをnumpy配列に変換して規格化
            y_vals = np.array(y_vals)
            max_v = np.max(np.abs(y_vals))
    
        print("max data=", max_v)
        y_plot = y_vals / max_v if max_v != 0 else y_vals   
        ax1.plot(x_vals, y_plot)
    
        #ax1.set_title("Normalized Electric Field $E_z$ (Max=1)")
        ax1.set_xlabel("Radius $r$ [m]")
        ax1.set_ylabel("Relative Amplitude")
        ax1.set_ylim(-1.1, 1.1)
        ax1.grid(True, linestyle=':')
        #ax1.legend(loc='lower right', fontsize='x-small', ncol=2)
    
        plt.tight_layout()
        plt.show()



# --- 球モデル (導体のみ, 境界面は全面 conductorBND) ---
class Sphere_Model(Meshed_Model):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.geometry = 'sphere'

    def Mesh(self, **kwargs):
        default_values = {"curveOrder": 3, "maxh": None, }
        default_values.update(kwargs)
        self.curveOrder = default_values["curveOrder"]
        a = self.a
        maxh = default_values["maxh"] or self.maxh

        ball = Sphere((0, 0, 0), a)
        ball.faces.name = "conductorBND"
        ball.mat("sig")
        #ball.maxh = a/10

        model = ball
        geo = OCCGeometry(model)
        with TaskManager():
            mesh = Mesh(geo.GenerateMesh(maxh=maxh)).Curve(3)

        self.sigma = mesh.MaterialCF({ "sig" : self.sig }, default=0)
        self.mesh = mesh
        return model, mesh


# --- 1/8 球モデル (球面 conductorBND と対称面 cutX / cutY / cutZ) ---
class Sphere_One_eighth_Model(Sphere_Model):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.geometry = 'sphere_one_eighth'

    def Mesh(self, **kwargs):
        default_values = {"curveOrder": 3, }
        default_values.update(kwargs)
        self.curveOrder = default_values["curveOrder"]
        a = self.a
        maxh = self.maxh

        ball = Sphere((0, 0, 0), a)
        box = Box((0, 0, 0), (2*a, 2*a, 2*a))
        octant = ball * box
        for face in octant.faces:
            c = face.center
            if abs(c.x) < 1e-9 * a:
                face.name = "cutX"
            elif abs(c.y) < 1e-9 * a:
                face.name = "cutY"
            elif abs(c.z) < 1e-9 * a:
                face.name = "cutZ"
            else:
                face.name = "conductorBND"
        octant.mat("sig")

        model = octant
        geo = OCCGeometry(model)
        with TaskManager():
            mesh = Mesh(geo.GenerateMesh(maxh=maxh)).Curve(3)

        self.sigma = mesh.MaterialCF({ "sig" : self.sig }, default=0)
        self.mesh = mesh
        return model, mesh
