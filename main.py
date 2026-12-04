import json,os,math
def med(a):
 a = sorted(a); n = len(a)
 return a[n//2] if n % 2 else 0.5*(a[n//2-1]+a[n//2])
def Q(a, q):
 a = sorted(a); n = len(a)
 if n == 1: return a[0]
 p = q*(n-1); i = int(p); f = p-i
 return a[i]*(1-f)+a[min(i+1, n-1)]*f
def mad(a, m=None):
 if m is None: m = med(a)
 return med([abs(x-m) for x in a])
L6 = math.log(6.0)
def da(t, v, z):
 n = len(t)
 zs = sorted(z)
 lo = 0
 bg = 0.9
 for i in range(1, n):
  if i > 0.6*n: break
  g = zs[i]-zs[i-1]
  if g > bg: bg = g; lo = i
 mn = zs[lo:]
 best = (0, mn[0])
 j = 0
 for i in range(len(mn)):
  while mn[i]-mn[j] > 0.4: j += 1
  if i-j+1 > best[0]: best = (i-j+1, mn[(j+i)//2])
 L = best[1]
 thr = L - L6
 cd = [zi < thr for zi in z]
 if sum(cd) <= 3:
  return [True]*n
 fa = next((i for i in range(n) if not cd[i]), n)
 early = [i for i in range(fa)]
 if early:
  ez = sorted((z[i], i) for i in early)
  cl = [[ez[0]]]
  for k in range(1, len(ez)):
   if ez[k][0]-ez[k-1][0] >= 0.35: cl.append([])
   cl[-1].append(ez[k])
  for cl in cl:
   ix = [i for _, i in cl]
   if len(ix) >= 6 and t[ix[-1]]-t[ix[0]] >= 10 and med([z[i] for i in ix]) > L-math.log(12.0):
    for i in ix: cd[i] = False
 sw = sum(1 for i in range(1, n) if cd[i] != cd[i-1])
 if sw >= 8 and sum(cd) >= 10:
  runs = sum(1 for i in range(n) if cd[i] and (i == 0 or not cd[i-1]))
  cz = sorted(z[i] for i in range(n) if cd[i])
  iqr = cz[(3*len(cz))//4]-cz[len(cz)//4]
  if runs >= 6 and iqr < 0.5 and med(cz) > L-math.log(12.0):
   return [True]*n
 return [not c for c in cd]
def dg(t, z):
 n = len(z)
 kp = [True]*n
 for _ in range(2):
  ix = [i for i in range(n) if kp[i]]
  m = len(ix)
  nk = kp[:]
  for pos, i in enumerate(ix):
   nb = [z[ix[k]] for k in range(max(0, pos-3), min(m, pos+4)) if k != pos]
   if len(nb) < 3: continue
   if max(nb)-min(nb) < 0.55 and abs(z[i]-med(nb)) > 1.1:
    nk[i] = False
  if nk == kp: break
  kp = nk
 return kp
def mb(t, z):
 sp = t[-1]-t[0]
 w = max(2.5, sp/55.0)
 minc = 8
 while True:
  bn = []
  cu = []
  sa = t[0]
  for i in range(len(t)):
   if cu and t[i]-sa >= w and len(cu) >= minc:
    bn.append(cu); cu = []; sa = t[i]
   cu.append(i)
  if cu: bn.append(cu)
  if len(bn) > 1 and len(bn[-1]) < 5:
   bn[-2] = bn[-2]+bn[-1]; bn.pop()
  if len(bn) >= 6 or minc <= 5: break
  minc -= 2
 out = []
 for b in bn:
  zz = [z[i] for i in b]; tt = [t[i] for i in b]
  zs = sorted(zz)
  lvl = Q(zz, 0.6)
  for k in range(len(zs)-1, 0, -1):
   if zs[k]-zs[k-1] >= 0.4 and len(zs)-k >= max(2, 0.25*len(zs)):
    lvl = med(zs[k:]); break
  out.append((med(tt), lvl, min(len(b), 10), tt[0], tt[-1], len(b)))
 return out
def W(xs, ys, ws, bs):
 k = len(bs)
 X = [[f(x) for f in bs] for x in xs]
 w = list(ws)
 cf = [0.0]*k
 for it in range(3):
  A = [[0.0]*k for _ in range(k)]; b = [0.0]*k
  for r in range(len(xs)):
   for a in range(k):
    b[a] += w[r]*X[r][a]*ys[r]
    for c in range(k):
     A[a][c] += w[r]*X[r][a]*X[r][c]
  M = [row[:]+[b[i]] for i, row in enumerate(A)]
  ok = True
  for c in range(k):
   piv = max(range(c, k), key=lambda r: abs(M[r][c]))
   if abs(M[piv][c]) < 1e-12: ok = False; break
   M[c], M[piv] = M[piv], M[c]
   for r in range(k):
    if r != c:
     f = M[r][c]/M[c][c]
     for cc in range(c, k+1): M[r][cc] -= f*M[c][cc]
  if not ok: return None, float('inf')
  cf = [M[i][k]/M[i][i] for i in range(k)]
  re_ = [ys[r]-sum(cf[a]*X[r][a] for a in range(k)) for r in range(len(xs))]
  s = 1.4826*mad(re_) + 1e-6
  w = [ws[r]*min(1.0, 2.0*s/max(abs(re_[r]), 1e-9)) for r in range(len(xs))]
 re_ = [ys[r]-sum(cf[a]*X[r][a] for a in range(k)) for r in range(len(xs))]
 s = 1.4826*mad(re_) + 1e-6
 sse = sum(ws[r]*(re_[r]**2 if abs(re_[r]) <= 2*s else 4*s*abs(re_[r])-4*s*s) for r in range(len(xs)))
 return cf, sse
def B(sse, np_, k, ws2):
 return np_*math.log(max(sse, 1e-12)/ws2) + k*math.log(max(np_, 3))
def fm(bn):
 xs = [b[0] for b in bn]; ys = [b[1] for b in bn]; ws = [float(b[2]) for b in bn]
 n = len(xs); ws2 = sum(ws)
 rs = {}
 c0, s0 = W(xs, ys, ws, [lambda x: 1.0])
 rs['const'] = (B(s0, n, 1, ws2), s0, c0, None)
 best = None
 for bi in range(1, n):
  tau = 0.5*(xs[bi-1]+xs[bi])
  for w in (0.0, 3.0, 7.0, 14.0, 28.0):
   def sfn(x, tau=tau, w=w):
    if w == 0: return 1.0 if x >= tau else 0.0
    return min(1.0, max(0.0, (x-tau)/w))
   def pfn(x, tau=tau, w=w):
    return max(0.0, x-tau-w)
   c, s = W(xs, ys, ws, [lambda x: 1.0, sfn, pfn])
   if c is None or c[1] < 0: continue
   vl = B(s, n, 4, ws2)
   if best is None or vl < best[0]: best = (vl, s, c, (tau, w))
 rs['trap'] = best
 pw = [0.0]; py = [0.0]; pyy = [0.0]
 for r in range(n):
  pw.append(pw[-1]+ws[r]); py.append(py[-1]+ws[r]*ys[r]); pyy.append(pyy[-1]+ws[r]*ys[r]*ys[r])
 def seg_sse(a, b):
  w = pw[b]-pw[a]; s = py[b]-py[a]
  return (pyy[b]-pyy[a])-s*s/max(w, 1e-12)
 cands = []
 for i1 in range(1, n-1):
  for i2 in range(i1+1, n):
   sse = seg_sse(0, i1)+seg_sse(i1, i2)+seg_sse(i2, n)
   cands.append((sse, i1, i2))
 cands.sort()
 best = None
 for _, i1, i2 in cands[:6]:
  t1 = 0.5*(xs[i1-1]+xs[i1]); t2 = 0.5*(xs[i2-1]+xs[i2])
  def e1(x, t1=t1, t2=t2): return 1.0 if t1 <= x < t2 else 0.0
  def e2(x, t2=t2): return 1.0 if x >= t2 else 0.0
  c, s = W(xs, ys, ws, [lambda x: 1.0, e1, e2])
  if c is None: continue
  vl = B(s, n, 5, ws2)
  if best is None or vl < best[0]: best = (vl, s, c, (t1, t2))
 rs['spike'] = best
 return rs
def rr(t, z, t0, bn=None):
 if bn and len(bn) >= 5:
  xs = [b[0] for b in bn]; ys = [b[1] for b in bn]; ws = [float(b[2]) for b in bn]
  re_ = []
  for i in range(1, len(xs)):
   tau = 0.5*(xs[i-1]+xs[i])
   c, s = W(xs, ys, ws, [lambda x: 1.0,
      lambda x, tau=tau: max(0.0, x-tau),
      lambda x, tau=tau: max(0.0, x-tau)**2])
   if c is None or c[1] < 0 or c[2] < -0.0005: continue
   re_.append((s, tau))
  th = min(re_)[1] if re_ else t0
 else:
  th = t0
 if len(t) > 400:
  step = len(t)/400.0
  ix = sorted(set(int(i*step) for i in range(400)) | {len(t)-1})
  t = [t[i] for i in ix]; z = [z[i] for i in ix]
 if not bn:
  cd = [0.5*(t[i-1]+t[i]) for i in range(1, len(t))]
  re_ = []
  for tau in cd:
   c, s = W(t, z, [1.0]*len(t), [lambda x: 1.0,
      lambda x, tau=tau: max(0.0, x-tau),
      lambda x, tau=tau: max(0.0, x-tau)**2])
   if c is None or c[1] < 0 or c[2] < -0.0005: continue
   re_.append((s, tau))
  if re_: th = min(re_)[1]
 pr = [z[i] for i in range(len(t)) if th-20 <= t[i] <= th+3]
 if len(pr) < 3: pr = [z[i] for i in range(len(t)) if t[i] < th]
 if not pr: return th
 ba = med(pr)
 se = [i for i in range(len(t)) if th+5 <= t[i] <= th+75 and z[i] > ba+0.15]
 if len(se) >= 5:
  tt = [t[i] for i in se]; zz = [z[i] for i in se]
  c, s = W(tt, zz, [1.0]*len(tt), [lambda x: 1.0, lambda x: x, lambda x: x*x])
  if c:
   a, b, cq = c[0]-ba, c[1], c[2]
   rts = []
   if abs(cq) < 1e-9:
    if b > 1e-9: rts = [-a/b]
   else:
    dc = b*b-4*cq*a
    if dc >= 0:
     rts = [(-b-math.sqrt(dc))/(2*cq), (-b+math.sqrt(dc))/(2*cq)]
   rts = [r for r in rts if th-10 <= r <= th+30]
   if rts: return max(rts)
 return th
def ro(t, z, kind, t0, ex=None):
 if len(t) > 400:
  step = len(t)/400.0
  ix = sorted(set(int(i*step) for i in range(400)) | {len(t)-1})
  t = [t[i] for i in ix]; z = [z[i] for i in ix]
 cd = [t0]
 for i in range(1, len(t)):
  mm = 0.5*(t[i-1]+t[i])
  if abs(mm-t0) <= 12: cd.append(mm)
 if len(cd) > 80:
  cd = [cd[int(i*(len(cd)-1)/79)] for i in range(80)]
 best = (float('inf'), t0)
 for tau in cd:
  pr = [z[i] for i in range(len(t)) if t[i] < tau]
  po = [z[i] for i in range(len(t)) if t[i] >= tau]
  if len(pr) < 3 or len(po) < 3: continue
  if kind == 'spike':
   t2 = ex
   c, s = W(t, z, [1.0]*len(t), [lambda x: 1.0,
      lambda x, tau=tau, t2=t2: 1.0 if tau <= x < t2 else 0.0,
      lambda x, t2=t2: 1.0 if x >= t2 else 0.0])
  else:
   c, s = W(t, z, [1.0]*len(t), [lambda x: 1.0, lambda x, tau=tau: 1.0 if x >= tau else 0.0])
  if s < best[0]: best = (s, tau)
 return best[1]
def S(t, v):
 n = len(t)
 if n == 0: return ("insufficient_data", None)
 z = [math.log(max(y, 1e-12)) for y in v]
 ac = da(t, v, z)
 ai = [i for i in range(n) if ac[i]]
 if len(ai) < 15: return ("insufficient_data", None)
 ta = [t[i] for i in ai]; za = [z[i] for i in ai]
 if ta[-1]-ta[0] < 14: return ("insufficient_data", None)
 kp = dg(ta, za)
 t2 = [ta[i] for i in range(len(ta)) if kp[i]]
 z2 = [za[i] for i in range(len(ta)) if kp[i]]
 dr = set()
 for i in range(1, len(t2)):
  if t2[i]-t2[i-1] >= 5:
   pr = [z2[k] for k in range(i) if t2[k] >= t2[i-1]-20]
   if len(pr) < 3: continue
   ba = med(pr)
   j = i
   while j < len(t2) and t2[j]-t2[i] <= 4 and z2[j] > ba+0.25:
    j += 1
   sg2 = list(range(i, j))
   if 1 <= len(sg2) <= 6 and j < len(t2) and z2[j] <= ba+0.25:
    if len(sg2) == 1 or z2[sg2[0]] >= z2[sg2[-1]]-0.05:
     dr.update(sg2)
 if dr:
  t2 = [t2[i] for i in range(len(t2)) if i not in dr]
  z2 = [z2[i] for i in range(len(z2)) if i not in dr]
 if len(t2) < 10: t2, z2 = ta, za
 bn = mb(t2, z2)
 if len(bn) < 4: return ("no_change", None)
 re_ = fm(bn)
 b0 = re_['const'][0]
 ys = [b[1] for b in bn]
 sb = 1.4826*mad([ys[i+1]-ys[i] for i in range(len(ys)-1)])/math.sqrt(2)
 sr = 1.4826*mad([z2[i+1]-z2[i] for i in range(len(z2)-1)])/math.sqrt(2) if len(z2) > 2 else sb
 sig = max(min(sb, sr), 0.015)
 me = min(max(0.16, 3.0*sig), 0.45)
 ch = None
 cd = []
 if re_['trap']:
  vl, s, c, (tau, w) = re_['trap']
  ps = max(bn[-1][0]-tau-w, 0.0)
  ef = c[1]+c[2]*ps
  end_rise = c[2]*ps
  if ef >= me and c[1] > -0.05:
   if end_rise > max(0.12, 0.22*ef) and ps >= 5:
    cd.append(('sustained_rise', vl, ef, tau, w, c))
   elif ps >= 7 or w <= 14:
    cd.append(('step_stable', vl, ef, tau, w, c))
   else:
    cd.append(('sustained_rise', vl, ef, tau, w, c))
 if re_['spike']:
  vl, s, c, (s1, s3) = re_['spike']
  cd.append(('spike_recovery', vl, c[1], s1, (s3, c[2]), c))
 cd = [c for c in cd if c[2] >= me]
 c2 = []
 for c in cd:
  if c[0] == 'spike_recovery':
   s2, rc = c[4]
   if abs(rc) > 0.55*c[2]: continue
   po = [x for x in t2 if x >= s2]
   if len(po) < 4 or (po and po[-1]-po[0] < 5): continue
   el = [x for x in t2 if c[3] <= x < s2]
   if len(el) < 3 or (el and el[-1]-el[0] < 2): continue
  c2.append(c)
 cd = c2
 if cd:
  cd.sort(key=lambda c: c[1])
  best = cd[0]
  sk = [c for c in cd if c[0] == 'spike_recovery']
  if sk and best[0] != 'spike_recovery' and sk[0][1] <= best[1]+3.5:
   best = sk[0]
  if b0 - best[1] >= 4 or (best[2] >= 6*sig and b0 - best[1] >= 2):
   ch = best
 if ch:
  lb, vl, ef, tau, ex, c = ch
  bp = med([z2[i] for i in range(len(t2)) if t2[i] < tau]) if any(x < tau for x in t2) else z2[0]
  ei = [i for i in range(len(t2)) if t2[i] >= tau and z2[i] > bp+0.5*ef]
  if 2 <= len(ei) <= 5 and lb != 'spike_recovery':
   fe = t2[ei[0]]
   pa = [x for x in ta if x < fe]
   if pa:
    mid = 0.5*(pa[-1]+fe)
    if ta[-1]-mid < 7:
     return ("insufficient_data", None)
  pr = [x for x in ta if x < tau]
  po = [x for x in ta if x >= tau]
  if len(pr) >= 6 and pr[-1]-pr[0] >= 10 and len(po) >= 7 and po[-1]-po[0] >= 14:
   if lb == 'spike_recovery':
    on = ro(t2, z2, 'spike', tau, ex[0])
   elif lb == 'sustained_rise':
    on = rr(t2, z2, tau, bn)
   else:
    on = ro(t2, z2, 'step', tau) - 0.3*(ex if isinstance(ex, (int, float)) else 0.0)
   on = min(max(on, t[0]), t[-1])
   return (lb, on)
 ba = med(z2[:max(5, len(z2)-5)])
 sg = 1.4826*mad([z2[i+1]-z2[i] for i in range(len(z2)-1)])/math.sqrt(2) + 1e-6
 te = ba + max(0.35, 5*sg)
 k = 0
 for i in range(len(z2)-1, -1, -1):
  if z2[i] > te: k += 1
  else: break
 if 2 <= k <= 5:
  first_elev_t = t2[len(t2)-k]
  pre_t = t2[len(t2)-k-1] if len(t2)-k-1 >= 0 else t2[0]
  mid = 0.5*(pre_t+first_elev_t)
  if ta[-1]-mid < 7:
   gap = first_elev_t-pre_t
   tail = z2[len(z2)-k:]
   decaying = all(tail[i] >= tail[i+1]-0.05 for i in range(len(tail)-1)) and tail[0]-tail[-1] > 0.3
   if not (gap >= 5 and decaying):
    return ("insufficient_data", None)
 return ("no_change", None)
def mn():
 id_ = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
 od = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
 os.makedirs(od, exist_ok=True)
 fs = []
 if os.path.isdir(id_):
  fs = sorted(f for f in os.listdir(id_) if f.endswith(".in"))
 for f in fs:
  with open(os.path.join(id_, f), encoding="utf-8") as fh:
   d = json.load(fh)
  lb, on = S(d["timestamps"], d["values"])
  out = {"label": lb, "onset_time": on}
  st = f[:-3]
  with open(os.path.join(od, st+".out"), "w", encoding="utf-8") as fh:
   fh.write(json.dumps(out)+"\n")
if __name__ == "__main__":
 mn()
