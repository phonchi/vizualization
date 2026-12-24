"""把 shoot_page.py 的截圖拼成總覽。用法：montage_shots.py <資料夾> <檔名前綴> <輸出前綴> <欄數> <每張格數> [縮放]"""
import sys
from pathlib import Path
from PIL import Image
d, pre, out, col, per = Path(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); z = float(sys.argv[6]) if len(sys.argv) > 6 else .52
fs = sorted(d.glob(pre + '*.png'))
for k in range(0, len(fs), per):
    ims = [Image.open(f).convert('RGB') for f in fs[k:k+per]]; ims = [i.resize((int(i.width*z), int(i.height*z))) for i in ims]
    w, h = max(i.width for i in ims), max(i.height for i in ims); sheet = Image.new('RGB', (w*col, h*-(-len(ims)//col)), 'white')
    for n, i in enumerate(ims): sheet.paste(i, (n % col*w, n//col*h))
    sheet.save(d/f'{out}_{k//per}.png'); print(d/f'{out}_{k//per}.png', sheet.size)
