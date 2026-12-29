"""Optional BUFR screen, independent of the IGRA wind comparisons."""
from pathlib import Path
from collections import Counter
import sys
import eccodes as ec
from region import MONTHS,inventory,output

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"qbo-sampling-envelope"))
from series import classify,messages,take,HIGH
from stations import digest


def count_levels(msg,code,start):
    h=ec.codes_new_from_message(msg)
    try:
        ec.codes_set(h,"unpack",1)
        assert ec.codes_get(h,"blockNumber")*1000+ec.codes_get(h,"stationNumber")==int(code[-5:])
        levels=ec.codes_get(h,"extendedDelayedDescriptorReplicationFactor")
        if levels:
            assert levels==len(ec.codes_get_array(h,"windSpeed"))
        else:
            assert not ec.codes_is_defined(h,"windSpeed")
        assert levels==take(msg,8*start+322,16)
        return levels
    finally:
        ec.codes_release(h)


def run(src,out,paths=None):
    sites=inventory(src/"igra2-station-list.txt")
    by={s[-5:]:s for s in sites}
    assert len(by)==len(sites)==67
    rows=[]
    for m in MONTHS:
        monthfile=paths[m] if paths else src/f"Upperair-BUFR_ECMWF_d{m}_c20171005.tar.gz"
        assert digest(monthfile)==HIGH[m]
        stats=Counter()
        counts={s:Counter() for s in sites}
        for member,offset,msg in messages(monthfile,stats):
            f,tag,numeric,prefix=classify(msg)
            if not numeric:
                continue
            i=8+int.from_bytes(msg[8:11],"big")
            key=msg[i+19:i+24].decode()
            if key not in by:
                continue
            station=by[key]
            t=counts[station]
            t["entries"]+=1
            if f!=309052:
                continue
            j=i+int.from_bytes(msg[i:i+3],"big")
            base=j+int.from_bytes(msg[j:j+3],"big")+4
            k=count_levels(msg,station,base)
            t["template"]+=1
            t["max_levels"]=max(t["max_levels"],k)
            t["dense"]+=int(k>300)
            t["empty"]+=int(k==0)
        for s,t in counts.items():
            rows.append(dict(station=s,month=m,messages=t["entries"],temp309052=t["template"],
                             most=t["max_levels"] if t["template"] else "",empty=t["empty"],dense=t["dense"]))
        print(m,stats,flush=True)
    output(out,"screen",rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
