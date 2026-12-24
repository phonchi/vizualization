# 距離：把度數當公里、只用 111 km/度、球面大圓、投影公里，四種算法。
import numpy as np
from gdms_toolkit import italy as it

def great_circle(lon1, lat1, lon2, lat2, R=6371.0):
    a1, a2, dl = np.radians(lat1), np.radians(lat2), np.radians(lon2 - lon1)
    h = np.sin((a2 - a1)/2)**2 + np.cos(a1)*np.cos(a2)*np.sin(dl/2)**2
    return 2*R*np.arcsin(np.sqrt(h))

for name, p, q in (("Amatrice–Norcia", (13.2335, 42.6983), (13.1092, 42.8303)),
                   ("同緯度東西 1 度", (12.0, 42.0), (13.0, 42.0)),
                   ("同緯度東西 1 度", (12.0, 37.0), (13.0, 37.0)),
                   ("米蘭–拿坡里", (9.19, 45.46), (14.27, 40.85))):
    dx, dy = q[0]-p[0], q[1]-p[1]
    (x1, y1), (x2, y2) = it.lonlat_to_km(*p), it.lonlat_to_km(*q)
    print(f"{name}  不修正經度 {111.2*np.hypot(dx, dy):6.1f}  乘 cos(緯度) "
          f"{111.2*np.hypot(dx*np.cos(np.radians((p[1]+q[1])/2)), dy):6.1f}  "
          f"大圓 {great_circle(*p, *q):6.1f}  EPSG:7794 {np.hypot(x2-x1, y2-y1):6.1f} km")
cells = it.testing_cells()
w = [np.ptp(c) for c in cells.corner_lon]; h = [np.ptp(c) for c in cells.corner_lat]
print(f"177 格換成經緯度外接框：寬 {min(w):.3f}–{max(w):.3f} 度，高 {min(h):.3f}–{max(h):.3f} 度")
box = sum(a*np.cos(np.radians(la))*b*111.2**2 for a, b, la in zip(w, h, cells.lat_c))
print(f"外接框面積合計 {box:,.0f} km2，方格本身 {cells.area_km2.sum():,.0f} km2")
