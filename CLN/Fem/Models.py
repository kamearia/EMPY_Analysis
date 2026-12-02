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
                          "Augumented": True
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
        # 低周波 CLN 用: 静的ソルブに固定する
        self.jomega = False


# --- 円柱モデル (導体のみ, 境界面 conductorBND / in / out) ---
class Cylinder_Model(Meshed_Model):

    def Mesh(self,**kwargs):
        import netgen.meshing as ngmeshing
        default_values = {"curveOrder":2, }
        default_values.update(kwargs)
        self.curveOrder=default_values["curveOrder"]
        h=self.h
        r=self.b
        a=self.a
        curveOrder=self.curveOrder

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
            mesh = Mesh(geo.GenerateMesh(maxh=a/2)).Curve(3)
        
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
        default_values = {"curveOrder": 2, }
        default_values.update(kwargs)
        self.curveOrder = default_values["curveOrder"]
        a = self.a

        ball = Sphere((0, 0, 0), a)
        ball.faces.name = "conductorBND"
        ball.mat("sig")
        #ball.maxh = a/10

        model = ball
        geo = OCCGeometry(model)
        with TaskManager():
            mesh = Mesh(geo.GenerateMesh(maxh=a/2)).Curve(3)

        self.sigma = mesh.MaterialCF({ "sig" : self.sig }, default=0)
        self.mesh = mesh
        return model, mesh


# --- 1/8 球モデル (球面 conductorBND と対称面 cutX / cutY / cutZ) ---
class Sphere_One_eighth_Model(Sphere_Model):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.geometry = 'sphere_one_eighth'

    def Mesh(self, **kwargs):
        default_values = {"curveOrder": 2, }
        default_values.update(kwargs)
        self.curveOrder = default_values["curveOrder"]
        a = self.a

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
        octant.maxh = a/10

        model = octant
        geo = OCCGeometry(model)
        with TaskManager():
            mesh = Mesh(geo.GenerateMesh(maxh=a/2)).Curve(3)

        self.sigma = mesh.MaterialCF({ "sig" : self.sig }, default=0)
        self.mesh = mesh
        return model, mesh
