"""Minimal Gaia TAP client (stdlib only): async query, optional VOTable upload."""
import io, csv, time, uuid, urllib.request, urllib.parse

BASE = "https://gea.esac.esa.int/tap-server/tap/"

def votable(name, cols, rows):
    f = io.StringIO()
    f.write('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
            '<RESOURCE><TABLE name="%s">' % name)
    for c, t in cols:
        f.write('<FIELD name="%s" datatype="%s"/>' % (c, t))
    f.write('<DATA><TABLEDATA>')
    for r in rows:
        f.write('<TR>' + ''.join('<TD>%s</TD>' % v for v in r) + '</TR>')
    f.write('</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>')
    return f.getvalue().encode()

class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None

def _open(req, timeout=300):
    return urllib.request.urlopen(req, timeout=timeout)

def query(q, upload=None, poll=5, maxwait=1800):
    params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q, "PHASE": "RUN",
              "MAXREC": "2000000"}
    if upload is None:
        req = urllib.request.Request(BASE + "async", urllib.parse.urlencode(params).encode())
    else:
        name, blob = upload
        params["UPLOAD"] = "%s,param:%s" % (name, name)
        b = uuid.uuid4().hex
        parts = [('--%s\r\nContent-Disposition: form-data; name="%s"\r\n\r\n%s\r\n' % (b, k, v)).encode()
                 for k, v in params.items()]
        parts.append(('--%s\r\nContent-Disposition: form-data; name="%s"; filename="%s.xml"\r\n'
                      'Content-Type: application/x-votable+xml\r\n\r\n' % (b, name, name)).encode() + blob + b'\r\n')
        parts.append(('--%s--\r\n' % b).encode())
        req = urllib.request.Request(BASE + "async", b''.join(parts),
                                     {"Content-Type": "multipart/form-data; boundary=" + b})
    opener = urllib.request.build_opener(NoRedirect)
    try:
        r = opener.open(req, timeout=300)
        loc = r.headers.get("Location") or r.geturl()
    except urllib.error.HTTPError as e:
        if e.code in (301, 302, 303):
            loc = e.headers["Location"]
        else:
            raise RuntimeError(e.read().decode()[:2000])
    t0 = time.time()
    while True:
        phase = _open(loc + "/phase").read().decode().strip()
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            raise RuntimeError(_open(loc).read().decode()[-1500:])
        if time.time() - t0 > maxwait:
            raise RuntimeError("timeout " + loc)
        time.sleep(poll)
    text = _open(loc + "/results/result", timeout=900).read().decode()
    return list(csv.DictReader(io.StringIO(text)))
