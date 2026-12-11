# Patch run_eb1129*.py verbatim -> *_dec.py (res 窓長分解のみ追加)
import sys

SRC = sys.argv[1]; DST = sys.argv[2]
t = open(SRC).read()

rep = []

# 1) WIN 分解定義
old = "ADAPS = (TSOF, TSOR)"
new = ("WIN13 = [w for w in WIN if len(w)==13]\n"
       "WINSH = [w for w in WIN if len(w)<13]\n"
       "assert set(WIN) == set(WIN13) | set(WINSH)\n"
       "ADAPS = (TSOF, TSOR)")
assert t.count(old) == 1, "ADAPS anchor"
t = t.replace(old, new); rep.append(("WIN13/WINSH defs", 1))

# 2) scan counters
old = "    n=zero=res=0; s5b=s3b=s5mb=s3mb=0; h5=[0]*13; h3=[0]*13"
new = "    n=zero=res=0; e13=sh=shonly=0; s5b=s3b=s5mb=s3mb=0; h5=[0]*13; h3=[0]*13"
assert t.count(old) == 1, "counters anchor"
t = t.replace(old, new); rep.append(("scan counters", 1))

# 3) res 判定の分解（res の集合論は verbatim と同一: WIN = WIN13 ∪ WINSH）
old = "            if any(w in s for w in WIN): res+=1"
new = ("            f13=any(w in s for w in WIN13); fsh=any(w in s for w in WINSH)\n"
       "            if f13: e13+=1\n"
       "            if fsh: sh+=1\n"
       "            if f13 or fsh: res+=1\n"
       "            if fsh and not f13: shonly+=1")
assert t.count(old) == 1, "res anchor"
t = t.replace(old, new); rep.append(("res decomposition", 1))

# 4) return dict
old = "    return dict(n=n,zero=zero,res=res,"
new = "    return dict(n=n,zero=zero,res=res,e13=e13,sh=sh,shonly=shonly,"
assert t.count(old) == 1, "return anchor"
t = t.replace(old, new); rep.append(("return dict", 1))

# 5) header
old = "\\tn\\tzero\\tres13%\\ts5_k4%"
new = "\\tn\\tzero\\tres13%\\texact13%\\tshort1012%\\tshortonly%\\ts5_k4%"
assert t.count(old) == 1, "header anchor"
t = t.replace(old, new); rep.append(("header", 1))

# 6) print line
old = "{d['zero']}\\t{100*d['res']/m:.2f}\\t\"\n"
new = "{d['zero']}\\t{100*d['res']/m:.2f}\\t{100*d['e13']/m:.2f}\\t{100*d['sh']/m:.2f}\\t{100*d['shonly']/m:.2f}\\t\"\n"
assert t.count(old) == 1, "print anchor"
t = t.replace(old, new); rep.append(("print line", 1))

open(DST, "w").write(t)
print("OK", SRC, "->", DST, rep)
