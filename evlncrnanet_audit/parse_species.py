import urllib.request
import xml.etree.ElementTree as ET

ids = [
    "KJ731903.1", "KJ732080.1", "KJ732143.1", "XR_969892.1",
    "NR_139742.1", "NR_139788.1", "NR_143570.1", "NR_143571.1",
    "NR_143573.1", "NR_143585.1", "NR_143590.1", "NR_143714.1",
    "NR_143731.1", "NR_143768.1", "NR_143772.1", "NR_140774.1",
    "NR_141631.1", "NR_141636.1", "NR_143947.1", "NR_143949.1",
    "NR_143950.1", "NR_143952.1", "NR_141704.1", "NR_141720.1",
    "NR_144062.1", "NR_144091.1", "NR_144119.1", "NR_143266.1",
    "NR_144287.1", "NR_144291.1", "NR_144556.1", "XR_561214.3"
]

id_str = ",".join(ids)
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id=" + id_str + "&retmode=xml"

req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
with urllib.request.urlopen(req) as response:
    xml_data = response.read()

root = ET.fromstring(xml_data)

orgs = {}
for doc in root.findall(".//DocSum"):
    title = ""
    for item in doc.findall("Item"):
        if item.attrib.get("Name") == "Title":
            title = item.text
    if title:
        words = title.split()
        species = f"{words[0]} {words[1]}" if len(words) >= 2 else words[0]
        orgs[species] = orgs.get(species, 0) + 1

print("\n=== TEST SETİNDEKİ 32 POZİTİFİN TÜR DAĞILIMI ===")
for org, count in sorted(orgs.items(), key=lambda x: x[1], reverse=True):
    print(f"{org}: {count}")
print(f"Toplam Pozitif: {sum(orgs.values())}")
