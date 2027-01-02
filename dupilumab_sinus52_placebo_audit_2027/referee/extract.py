from zipfile import ZipFile
import xml.etree.ElementTree as ET
import sys, csv

with ZipFile(sys.argv[1]) as z:
    strings=[''.join(r.itertext()) for r in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    sheet=ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
    out=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    for row in sheet.findall('.//{*}row'):
        fields=['']*8
        for c in row.findall('{*}c'):
            v=c.findtext('{*}v')
            if v is None: continue
            fields[ord(c.get('r')[0])-65]=strings[int(v)] if c.get('t')=='s' else v
        if fields[1]: out.writerow(fields)
