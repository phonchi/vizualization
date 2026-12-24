# 射線法判斷點在不在多邊形內，並和 Matplotlib 與 HORUS 的旗標對照。
import numpy as np
from matplotlib.path import Path
from gdms_toolkit import italy as it

def inside(px, py, vx, vy):
    """由 (px, py) 往右射一條線，跨過奇數條邊就在內部。頂點 vx, vy 首尾相同。"""
    odd = np.zeros(len(px), bool)
    for x1, y1, x2, y2 in zip(vx[:-1], vy[:-1], vx[1:], vy[1:]):
        cross = (y1 > py) != (y2 > py)                    # 兩端在射線的上下兩側
        with np.errstate(divide="ignore", invalid="ignore"):
            odd ^= cross & (px < x1 + (py - y1)*(x2 - x1)/(y2 - y1))
    return odd

print("小方塊：", inside(np.array([1., 3.]), np.array([1., 1.]), np.array([0, 0, 2, 2, 0]), np.array([0, 2, 2, 0, 0])))
h, P = it.load_horus(), it.collection_polygon()
lon, lat, vx, vy = h.lon.to_numpy(), h.lat.to_numpy(), P.lon.to_numpy(), P.lat.to_numpy()
mine = inside(lon, lat, vx, vy)
print("在 S 內", mine.sum(), "，與 Matplotlib 不同", int((mine != Path(np.c_[vx, vy]).contains_points(np.c_[lon, lat])).sum()))
print("與 HORUS 旗標不同", int((mine != h.in_cpti15).sum()))
x, y = it.lonlat_to_km(lon, lat)
bad = mine != h.in_cpti15.to_numpy()
near = []
for px, py in zip(lon[bad], lat[bad]):                    # 每個差異點到各邊的最短距離，度換成公里
    X, Y = (vx - px)*111.2*np.cos(np.radians(py)), (vy - py)*111.2
    dx, dy = np.diff(X), np.diff(Y)
    s = np.clip(-(X[:-1]*dx + Y[:-1]*dy)/(dx**2 + dy**2), 0, 1)
    near.append(np.hypot(X[:-1] + s*dx, Y[:-1] + s*dy).min())
print(f"差異點離邊界 {min(near):.1f}–{max(near):.1f} km，其中旗標說在區內的 {int(h.in_cpti15[bad].sum())} 個")
print("改在公里平面上判斷，不同的有", int((mine != inside(x, y, P.x_km.to_numpy(), P.y_km.to_numpy())).sum()))
print("經緯度寫反，剩下", int(inside(lat, lon, vx, vy).sum()))
area = 0.5*np.sum(P.x_km.values[:-1]*P.y_km.values[1:] - P.x_km.values[1:]*P.y_km.values[:-1])
print(f"頂點 {len(P)-1} 個，有號面積 {area:,.0f} km2（負值表示順時針）")
