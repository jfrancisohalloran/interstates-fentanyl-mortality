"""Press-release sales whose price sentence names a gun or ammunition, flagged so that code/159 leaves them out.

Rule: the release sentence that holds the reading's quote names a gun or ammunition, by code/158's words. The name of the
Bureau of Alcohol, Tobacco, Firearms and Explosives does not count.
Every sentence the words matched was then read, and READ records what the gun was doing there:
  same deal   the drug was sold in the same deal as a gun, which had its own price
  other deal  the gun belongs to another deal or event told in the same sentence
  armed       the seller carried a gun
No flagged price covers a gun, because prices that also paid for one were not extracted. The script stops if the words and
the readings disagree.
Inputs: the structured readings of the releases and the releases' texts, which the archive does not include (README.txt).
Writes key, gun_in_sentence, gun_reading for every sale read, priced or not. It holds release keys, no names or text. The
price panel takes its column gun_in_sentence from this file.
Usage:  python3 -I code/292_doj_gun_flags.py READINGS_JSONL RELEASES_JSONL_GZ OUT_FLAGS_CSV
"""
import csv
import gzip
import json
import re
import sys

READ = {"ea0f86ca-c0ff-4810-8f81-8ffafe7e13d3#0": "same deal", "6eb6ea6a-3624-4096-9ddc-6488d9a8fde3#1": "same deal",
        "e5a98c9b-d80a-457f-bc4e-e9c329cb5974#0": "same deal", "6f772583-0bda-4e75-8212-f9a833cf2d08#0": "same deal",
        "0c624c86-d043-4e05-a734-ae8a41ebcff7#0": "same deal", "0c624c86-d043-4e05-a734-ae8a41ebcff7#1": "same deal",
        "e0c59f50-f1e3-4abc-aef9-808daa2c5ee8#0": "same deal", "57af102d-36bc-49dc-87cd-87eaf334e635#0": "same deal",
        "f5cbeb57-995c-4737-bc0b-5563557ea389#0": "other deal", "f5cbeb57-995c-4737-bc0b-5563557ea389#1": "other deal",
        "c28a4655-22ee-4f95-bc9c-4d9e4759d9e9#0": "other deal", "8bb4d20f-5e25-4cab-8138-3b6e3c7dbf50#1": "other deal",
        "0c624c86-d043-4e05-a734-ae8a41ebcff7#2": "other deal", "0c624c86-d043-4e05-a734-ae8a41ebcff7#3": "other deal",
        "6ebebb7b-f705-4135-af51-d922519869d2#0": "armed", "643b1824-6a72-4462-9114-1af25c8e5354#0": "armed",
        # not in the price models: oxymorphone, in two releases, and a sale with no amount
        "7a96d2ce-ffa9-4c47-a8d3-d4181e08251d#0": "other deal", "7a96d2ce-ffa9-4c47-a8d3-d4181e08251d#1": "other deal",
        "a30d8d10-1447-4924-9e0f-1280ef938fd9#1": "other deal", "3a1d138a-c646-465e-98ec-536c846c1b3a#1": "same deal"}
GUN = re.compile(r"\b(?:guns?|firearms?|rifles?|pistols?|handguns?|revolvers?|shotguns?|ammunition)\b", re.I)   # code/158's words
ATF = re.compile(r"Alcohol,? Tobacco,? (?:and )?Firearms(?:,? (?:and|&) Explosives)?", re.I)
NO_END = r"(?<!\bMr)(?<!\bMs)(?<!\bDr)(?<!\bSt)(?<!\bJr)(?<!\bSr)(?<!\bNo)(?<!\bU\.S)(?<!\bLt)(?<!\b[A-Z])(?<!\bMrs)(?<!\bSgt)"
END = re.compile(NO_END + r"[.!?][\"')]*\s+(?=[\"'(]?[A-Z0-9])")


def clean(t):
    for a, b in (("\u201c", '"'), ("\u201d", '"'), ("\u2019", "'"), ("\u2018", "'"), ("\xa0", " ")):
        t = (t or "").replace(a, b)
    return re.sub(r"\s+", " ", t).strip()


def sentence(text, quote):
    """The release sentence, or sentences, that hold the quote."""
    a = text.lower().find(quote.lower().rstrip(" ."))
    if a < 0 or not quote:
        return None
    b = a + len(quote.rstrip(" ."))
    ends = [0] + [m.end() for m in END.finditer(text)] + [len(text)]
    return text[max(e for e in ends if e <= a):min(e for e in ends if e >= b)]


if __name__ == "__main__":
    readingsf, relf, outf = sys.argv[1:4]
    with gzip.open(relf, "rt", encoding="utf-8") as fh:
        text = {r["uuid"]: clean(r["text"]) for r in map(json.loads, fh)}
    rows, lost = [], 0
    for line in open(readingsf, encoding="utf-8"):
        r = json.loads(line)
        for k, s in enumerate((r.get("out") or {}).get("sales") or []):
            q = clean(s.get("quote"))
            t = sentence(text[r["custom_id"]], q)
            lost += t is None
            rows.append((f"{r['custom_id']}#{k}", bool(GUN.search(ATF.sub(" ", q if t is None else t)))))
    found = {k for k, g in rows if g}
    if found != set(READ):
        sys.exit(f"words and readings disagree: not read {sorted(found - set(READ))}; read but not matched {sorted(set(READ) - found)}")
    with open(outf, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["key", "gun_in_sentence", "gun_reading"])
        w.writerows((k, g, READ.get(k, "")) for k, g in rows)
    print(len(rows), "sales read;", len(found), "with a gun or ammunition in the price sentence;", lost, "quotes not found in their release")
