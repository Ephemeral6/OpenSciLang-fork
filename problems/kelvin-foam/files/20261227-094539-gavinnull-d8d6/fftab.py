import json,glob,sys
print('%-22s %4s %5s %5s %5s %5s %-17s %-9s %-9s %-9s %-9s %s' % ('file','n','nvar','ncons','rank','red','S','|g|','kkt_rel','hess_min','hess_max','n_neg'))
for f in sorted(glob.glob('ff/*.txt')):
    t=open(f).read().strip()
    if not t: print(f,'pending'); continue
    o=json.loads(t.splitlines()[-1])
    print('%-22s %4d %5d %5d %5d %5d %.13f %.2e %.2e %.4f %.4f %d  maxcons=%.1e volsum=%.1e' % (f[3:-4],o['n'],o['nvar'],o['ncons'],o['rank'],o['reduced_dim'],o['S'],o['grad_norm'],o['kkt_rel_residual'],o['hess_min'],o['hess_max'],o['n_neg'],o['max_cons'],o['volsum_err']))
