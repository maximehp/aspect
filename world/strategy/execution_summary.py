"""Derive whole and aligned first-pair wall rates from a fresh clock table."""
import argparse,csv,math
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('table')
    p.add_argument('base',help='reference mode in this same table')
    a=p.parse_args()
    with open(a.table,newline='') as f:rows={r['mode']:r for r in csv.DictReader(f)}
    b=rows[a.base]
    print('mode       ms      FPS  base/current  bothOrders   pairMs   pairFPS   p95ms   MetalMB  crossover')
    for key,r in rows.items():
        if any(r[x]!=b[x] for x in ('scene','radius','power','n')):
            raise ValueError('different workloads, power or lengths')
        n=int(r['n']);t=float(r['mean']);prev=float(b['mean'])
        if n<4 or n%2 or abs((float(r['run1'])+float(r['run2']))/2-t)>2e-5:
            raise ValueError('both orders required')
        pair=(float(r['cold'])+float(r['next']))/2
        both=all(float(r[j])<float(b[j]) for j in ('run1','run2'))
        cross=max(1,math.ceil((float(r['pre'])-float(b['pre']))/(prev-t))) if t<prev else '-'
        print(f"{key:6s} {t:8.2f} {1000/t:7.3f} {prev/t:13.3f} {str(both):>10} {pair:8.2f} {1000/pair:8.3f} {float(r['p95']):7.2f} {float(r['metal']):9.1f} {str(cross):>10}")
    print('Clock ratios only. Check optics and image gates independently. Crossover projects measured pre-cost plus N times this short mean.')
if __name__=='__main__':main()
