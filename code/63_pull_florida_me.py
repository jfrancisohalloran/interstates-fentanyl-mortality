#!/usr/bin/env python3
"""Florida Medical Examiners Commission drug reports: fentanyl deaths by Medical Examiner district.

Usage (from the repo root; any working directory works):
    python -I code/63_pull_florida_me.py [--offline]
Always run with -I: the script parses downloaded PDFs, which are untrusted data (they are read with
pdfplumber, pre-scanned with PyMuPDF and, for one map page per report, read with the pdftotext binary;
nothing in them is executed). Needs pdfplumber. Optional: PyMuPDF (only speeds up finding the pages:
about 1.5 minutes instead of about 20 for a full rebuild) and pdftotext (Xpdf or poppler; only for the
district-coverage notes).

Source: "Drugs Identified in Deceased Persons by Florida Medical Examiners", Florida Department of Law
Enforcement (FDLE) for the Medical Examiners Commission (MEC). Annual reports cover January-December,
interim reports January-June. Fentanyl is tracked from 2003; district tables for fentanyl start with
the 2014 interim report, and for fentanyl analogs with the 2016 interim report.

1. FETCH  every edition in REPORTS into data/raw/fl_me_reports/pdf/ (earlier versions of the same edition
          into pdf/superseded/), byte for byte. FDLE's web site sits behind an Akamai edge that answers
          scripted clients with HTTP 403, so each PDF is fetched from the Internet Archive's raw replay
          (https://web.archive.org/web/<timestamp>id_/<FDLE URL>) of FDLE's own URL, and its SHA-1 must equal
          the archive's CDX digest (recorded below). Files already present with the right SHA-1 are reused;
          --offline never downloads.
2. PARSE  with pdfplumber: the "Fentanyl Deaths" and "Fentanyl Analog(s) Deaths" district tables, the
          Fentanyl and Fentanyl Analogs rows of the statewide summary table ("Summary of Drug-Related
          Deaths" / "Summary of Drug Occurrences in Decedents"); with pdftotext, the county listing and the
          "*Covered by" notes on the district map page.
3. CHECK  every district table: period subtitle, total = cause + present on each row, district rows sum to
          the printed "Statewide Totals" row, which must equal the summary table; superseded versions vs the
          current; each edition's map listing vs the district -> county mapping.
4. WRITE  fl_me_fentanyl_district_year.csv, fl_me_fentanyl_statewide.csv, fl_me_district_counties.csv,
          fl_me_district_coverage.csv, sources.csv, README.md and MANIFEST.sha256. Files are rewritten only
          when their bytes change. Nothing outside data/raw/fl_me_reports/ is written.
"""
import argparse
import base64
import csv
import datetime as dt
import hashlib
import io
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / 'data' / 'raw' / 'fl_me_reports'
PDF_DIR = OUT / 'pdf'
SUP_DIR = PDF_DIR / 'superseded'
UA = 'county-research FL ME drug reports (academic research script; Python urllib)'
WAYBACK = 'https://web.archive.org/web/{ts}id_/{url}'
GETDOC = 'http://www.fdle.state.fl.us{port}/Content/getdoc/{guid}/{name}'
KENTICO = 'http{s}://www.fdle.state.fl.us{port}/MEC/Publications-and-Forms/Documents/Drugs-in-Deceased-Persons/{name}'
ASSET = 'https://www.fdle.state.fl.us/getContentAsset/{guid}/73aabf56-e6e5-4330-95a3-5f2a270a1d2b/{name}'


def getdoc(guid, name, port=''):
    return GETDOC.format(port=port, guid=guid, name=name)


def kentico(name, s='', port=''):
    return KENTICO.format(s=s, port=port, name=name)


# ---------------------------------------------------------------------------------------------
# 1. The editions. key = <data year><A annual | I interim>. ts/url = the Internet Archive capture that
#    is fetched (url is FDLE's own URL as archived); sha1 = the capture's CDX digest (base32 SHA-1 of the
#    PDF). current = FDLE's current-site (dotCMS, since autumn 2025) URL of the same edition, and cur_ts the
#    capture of that URL whose digest equals sha1, i.e. the file still served by FDLE is byte-identical.
#    All captures were found with the CDX API (web.archive.org/cdx/search/cdx) on 2026-10-28; captures of
#    exactly 1,048,576 or 5,242,880 bytes are crawler-truncated prefixes of the files below and are not used.
# ---------------------------------------------------------------------------------------------
REPORTS = [
    dict(key='2001A', ts='20110918121653', sha1='4SCAGKIG5STSNAGZ27LXGQR4SQKODMOE',
         url=getdoc('b0c1c092-545e-4ef5-ba6f-2d6f5ba67620', 'MEC-2001-Drug-Report-pdf.aspx', ':80')),
    dict(key='2002I', ts='20110918031554', sha1='FL5YP7KVBZIFBIJRGUZ7MKXKIW2JZ3CF',
         url=getdoc('b4c8885e-740d-47a5-931b-99c88d43ab4f', 'MEC-2002-Interim-Drug-Report-pdf.aspx', ':80')),
    dict(key='2002A', ts='20110918045440', sha1='DHJTRUWB5DBLB5LT6EDE7ZGWHZNV6OBO',
         url=getdoc('b18daac1-fc93-46d2-9728-09543cd4ba1a', 'MEC-2002-Drug-Report-pdf.aspx', ':80')),
    dict(key='2003I', ts='20110918203755', sha1='VQVZZHH7OG5LHZGF5HEJDOZOE3Y63TZA',
         url=getdoc('31232659-8160-45d7-a570-a880b9e25441', 'MEC-2003-Interim-Drug-Report-pdf.aspx', ':80')),
    dict(key='2003A', ts='20110918030556', sha1='LTS6BRIV7I3HDW6C6M3EMVOVWMHTUH7F',
         url=getdoc('0977ca35-ee59-4067-9c8e-857ca2b477cc', 'MEC-2003-Drug-Report-pdf.aspx', ':80')),
    dict(key='2004I', ts='20110918021248', sha1='7AAGKSC6Q46UXQWLQYHDPYEMPBRLFJQA',
         url=getdoc('ed88a22d-087d-48c3-9159-134b64fdd52e', 'MEC-2004-Interim-Drug-Report-pdf.aspx', ':80')),
    dict(key='2004A', ts='20110918232000', sha1='27ATJAWUPQMKO5SZDIDF3LQWWJ7RSEUX',
         url=getdoc('255fbbe2-d6b1-458d-a942-3c881f90c3e0', 'MEC-2004-Drug-Report-pdf.aspx', ':80')),
    dict(key='2005I', ts='20101206050710', sha1='NKBKLXB3SQMYPW4ITRWE7WG675NTISKI',
         url=getdoc('b2b32831-ec40-4c82-9c2c-560f67dcfbfd', 'MEC-2005-Interim-Drug-Report-pdf.aspx')),
    dict(key='2005A', ts='20101206045949', sha1='PZJOOQEBPOS3Q6SYUJTXNIB2ASFFCJV4',
         url=getdoc('de5de06c-abc5-49e0-b99e-a3054adb7441', 'MEC-2005-Drug-Report-pdf.aspx')),
    dict(key='2006I', ts='20101206050632', sha1='OKYCISFYBHCKUZ7CZHLMNVZ67BN4JPCS',
         url=getdoc('cc79ef1a-e080-47c9-8598-cd9b3b333d8a', 'MEC-2006-Interim-Drug-Report-pdf.aspx')),
    dict(key='2006I', version='superseded', ts='20101205201227', sha1='O7TVETHLKKJYZVKI77WSQBQ2ZISRE62O',
         url=getdoc('a7cbbb18-2972-4ec7-b0fd-8d631673e18b', '2006InterimReport.aspx'),
         note='October 2006 file; the current file is the same PDF plus an incremental update (November 2006, '
              'metadata only): extracted text is identical'),
    dict(key='2006A', ts='20101206045637', sha1='LG5CS4C5SMKQHR3JQTY4SZ6FWBUF7HLT',
         url=getdoc('859b38bf-f64c-43af-b68f-4a40d85e4820', 'MEC-2006-Drug-Report-pdf.aspx')),
    dict(key='2007I', ts='20101206050217', sha1='K642TZDSHOWLULRMPJVFNUHKN4HUKZPA',
         url=getdoc('0990049a-07cf-4f9d-9cfd-16f7ec71c94b', 'MEC-2007-Interim-Drug-Report-pdf.aspx')),
    dict(key='2007A', ts='20101206050024', sha1='AHCGIVH25PMDWS4AGV2G32RJBTPVQNKF',
         url=getdoc('7a503846-3190-4c7d-9ea4-dbe157c3e348', 'MEC-2007-Drug-Report-pdf.aspx')),
    dict(key='2008I', ts='20101206050456', sha1='DZDMTCIDBLXHZ32M2JS2TID7DVLKDXIO',
         url=getdoc('8f1152fc-72ac-457e-85d4-7d6e698f56d4', 'MEC-2008-Interim-Drug-Report-pdf.aspx')),
    dict(key='2008A', ts='20101206050245', sha1='ZAKOJFV6XQ5UCFBTYBKCQ7FEHUAZWIQI',
         url=getdoc('ec6297dd-69cb-40b8-9930-5ce81c06a596', 'MEC-2008-Drug-Report.aspx')),
    dict(key='2009I', ts='20091129123609', sha1='7EBAEPVXWS6QMHHEXT5J4BNSQYWVZGOB',
         url=getdoc('7f31b3d3-cff8-4f25-a04d-51f11b018e32', 'MEC-2009-Interim-Drug-Report.aspx', ':80')),
    dict(key='2009A', ts='20101206050800', sha1='OYY6GRCYLFMTQCW5LRIKUQFF6PBIXQHQ',
         url=getdoc('620f3d29-ba16-40fa-aad1-ee199dd27116', '2009-Drug-Report.aspx'),
         note='September 2010 revision; the copy linked from FDLE\'s report list (2010-2016)'),
    dict(key='2009A', version='superseded', ts='20101205201140', sha1='Q3LSSJHXSMBJVX52UG2Y6E2DBZ6MJ6T4',
         url=getdoc('742e2162-c1de-4ecd-bce4-857a32c6f42e', '2009-Drug-Report.aspx'),
         note='June 2010 original (first archived 2010-07-12); the September 2010 revision changed a few counts in '
              'the oxycodone, methadone and cocaine by-age tables'),
    dict(key='2010I', ts='20101205193216', sha1='J7BU6ZJ6Z3T4HFBI6O4EBR6SFZE3OCH3',
         url=getdoc('8a59bd00-c38d-4be1-ac06-715a273b552e', 'MEC-2010-Interim-Report.aspx')),
    dict(key='2010A', ts='20130730212429', sha1='L4R2WKKF6YC6TMOZTT7A4L6P5LNMAATM',
         url=getdoc('59a8c497-5d9e-4954-b4d7-5dff6bb06e46', '2010-Drug-Report.aspx')),
    dict(key='2011I', ts='20130730215407', sha1='ICUCYKSBS6JZ2WOQUHGGCGMH2HUDBG63',
         url=getdoc('2f283e2e-a2b5-403b-865e-0a7e8fef6f28', '2011-Interim-Drug-Report.aspx')),
    dict(key='2011A', ts='20130122140457', sha1='5OV5TDNIM2ZHVJFSPEUQOHLXGLFHUPXV',
         url=getdoc('fa86790e-7b50-45f3-909d-c0a4759fefa8', '2011-Drug-Report_Final.aspx', ':80'),
         note='November 2012 revision'),
    dict(key='2011A', version='superseded', ts='20121029202328', sha1='MROKT4UMIJZ27UVK73DGNWKCNRT6CBFR',
         url=getdoc('fa86790e-7b50-45f3-909d-c0a4759fefa8', '2011-Drug-Report_Final.aspx', ':80'),
         note='October 2012 original; the November 2012 revision changed only percentages in the "Prescription Drugs '
              'in Medical Examiner Cases" table'),
    dict(key='2012I', ts='20130413090357', sha1='4J43J7H2VJNS2DB3OQJPYPHKSOQVTMUH',
         url=getdoc('9c4df7c2-4b07-4f7a-acfb-6461719c0e44', '2012-interim-drug-reportFINAL.aspx', ':80'),
         current=ASSET.format(guid='cad61303-9fc1-4fa0-a192-a6df13a5b054',
                              name='2012-interim-drug-reportFINAL.pdf?language=en'), cur_ts='20260713211304'),
    dict(key='2012A', ts='20130927113912', sha1='W6W5AC5STFHVY5ZWAZT2K3RFF4YDU6NB',
         url=getdoc('79241c67-253b-45eb-a238-1a07cf4a2a0c', '2012-Drug-Report_Final.aspx', ':80')),
    dict(key='2013I', ts='20151005101837', sha1='IG6MNEFDAAEYKIK3225GZP5CVUZDOOMH',
         url=getdoc('5de77741-a6bd-4a88-8000-ce9431321a6c', '2013-Interim-Report-Final-(1).aspx')),
    dict(key='2013A', ts='20150126041551', sha1='33LCLZYDROB6OKLN34YZ44QIZ6C5ZIZI',
         url=getdoc('05c6ff97-00cc-49b2-9ca5-5dacd4539b1a', '2013-Annual-Drug-Report-(2).aspx', ':80'),
         note='the copy FDLE still served at its 2018 report URL (PDF modified 2014-10-17)'),
    dict(key='2013A', version='superseded', ts='20151005100519', sha1='Q5MTY3DMXK77ISXYKGUNWDOJWPYPS5TG',
         url='http://www.fdle.state.fl.us/Content/Medical-Examiners-Commission/MEC-Publications-and-Forms/'
             'Documents/2013-Annual-Drug-Report.aspx',
         note='earlier save of the same report (PDF created and modified 2014-10-02): extracted text is identical'),
    dict(key='2014I', ts='20150910030904', sha1='6ICCXA34KRWZ4IEIEYMM45CD3EASXEBB',
         url='http://www.fdle.state.fl.us/Content/Medical-Examiners-Commission/MEC-Publications-and-Forms/'
             'Documents/2014-Interim-Drug-Report-FINAL.aspx'),
    dict(key='2014A', ts='20191224065202', sha1='JEW2OKBULJICGA3XANUQOH4UJBQEVPMG',
         url=kentico('2014-Annual-Drug-Report-FINAL.aspx', port=':80')),
    dict(key='2015I', ts='20180507093538', sha1='LVEC2BP6MVZOTSHG6WG5FBT6B7Y2PLJL',
         url=kentico('2015-Interim-Drug-Report-FINAL.aspx', port=':80')),
    dict(key='2015A', ts='20171117090404', sha1='DXCBGLL5K2QAWECAG2EOGRDSZTQ5Y7HD',
         url=kentico('2015-Annual-Drug-Report.aspx')),
    dict(key='2016I', ts='20191025003030', sha1='J4UFQX4IOZF7M6JNSXPFFK7B6C2HEX6K',
         url=kentico('2016-Interim-Drug-Report.aspx', port=':80'),
         current=ASSET.format(guid='6cff331e-42c9-4ada-94a9-5161ad753c68', name='2016-Interim-Drug-Report.pdf'),
         cur_ts='20260109001452'),
    dict(key='2016A', ts='20171116112352', sha1='7BPV5DWJ6TF3S3JP4CVTAZCK3L4PMINC',
         url=kentico('2016-Annual-Drug-Report.aspx'),
         current=ASSET.format(guid='c88ac317-2911-4833-98ea-07af5e7bcc01',
                              name='2016-Annual-Drug-Report.pdf?language=en'), cur_ts='20260109071423'),
    dict(key='2017I', ts='20180428073937', sha1='X3JMEPSTSJT5AFK5B7XPPEAGXOJSEOSY',
         url=kentico('2017-Interim-Drug-Report.aspx'),
         current=ASSET.format(guid='37bd69c9-4fdd-4e91-b99a-b05c52dac803', name='2017-Interim-Drug-Report.pdf'),
         cur_ts='20260109115223'),
    dict(key='2017A', ts='20191025023513', sha1='BSBQCJJSNXFSI7O773C2XAGXEEPMIADC',
         url=kentico('2017-Annual-Drug-Report.aspx', port=':80'),
         current=ASSET.format(guid='1d0807e0-d80b-4877-b92e-76a4505135ca', name='2017-Annual-Drug-Report.pdf'),
         cur_ts='20260109160522'),
    dict(key='2018I', ts='20191025023105', sha1='ACQPWIJPCDR5I2X3RG4X54EA2COGINXL',
         url=kentico('2018-Interim-Drug-Report-FINAL.aspx', port=':80'),
         current=ASSET.format(guid='37f60323-3d81-411e-aa8d-c759749d26e9',
                              name='2018-Interim-Drug-Report-FINAL.pdf?language=en'), cur_ts='20260611072728'),
    dict(key='2018A', ts='20191121220424', sha1='VYSIEUN6HCGZUWSLTVGRD3SYAJJ3L5BT',
         url=kentico('2018-Annual-Drug-Report.aspx', port=':80'),
         current=ASSET.format(guid='3b14555f-f3fe-40a8-8db8-43ea947b4eae', name='2018-Annual-Drug-Report.pdf'),
         cur_ts='20260109025417'),
    dict(key='2019I', ts='20210615034444', sha1='2CVWQJLPAXO2YMAA2BT3PSBHKZTWPIYL',
         url=kentico('2019-Interim-Drug-Report-FINAL.aspx'),
         current=ASSET.format(guid='57b25139-1712-4c34-9e6c-14a8f97f2db6',
                              name='2019-Interim-Drug-Report-FINAL.pdf'), cur_ts='20260109013234'),
    dict(key='2019A', ts='20210615034452', sha1='CX2ASV3VRHJ7XCDO5LRCSKVU5DMC5OBG',
         url=kentico('2019-Annual-Drug-Report.aspx'),
         current=ASSET.format(guid='3f4d1603-c897-40c2-a75b-b49c37594709',
                              name='2019-Annual-Drug-Report.pdf?language=en'), cur_ts='20251111021100'),
    dict(key='2020I', ts='20210628140703', sha1='7WSXWFB6KX22PZBBMSOXWBP62DIQQHV5',
         url=kentico('2020-Interim-Drug-Report-FINAL.aspx', s='s'),
         current=ASSET.format(guid='22ed104d-1940-485f-98d7-babafc2440cb',
                              name='2020-Interim-Drug-Report-FINAL.pdf?language=en'), cur_ts='20260111120741'),
    dict(key='2020A', ts='20220512162314', sha1='URAPEKV6HLEHDMTJIZADUN5BYV6JXR22',
         url=kentico('2020-Annual-Drug-Report-FINAL.aspx'),
         current=ASSET.format(guid='a6230b0e-2d1d-4734-9cb1-54c61193fbca',
                              name='2020-Annual-Drug-Report-FINAL-UPDATED.pdf?language=en'), cur_ts='20251111011510',
         note='"Amended April 2022": the number of deaths investigated was corrected to exclude cremation approvals'),
    dict(key='2020A', version='superseded', ts='20211204100842', sha1='TM6R4ABF32ZCDDHIRMYGUQWOXAUXKNZE',
         url=kentico('2020-Annual-Drug-Report-FINAL.aspx'),
         note='November 2021 original; the amendment changed the deaths-investigated total and a few pages, not '
              'the fentanyl or analog tables (see Checks)'),
    dict(key='2021I', ts='20220711152124', sha1='HY5TFK2TJSCX34ONRITTBMEXNJZBY65U',
         url=kentico('2021-Interim-Drug-Report-FINAL.aspx', s='s'),
         current=ASSET.format(guid='61b302a8-41fe-4041-ac7e-054623dea93b',
                              name='2021-Interim-Drug-Report-FINAL.pdf'), cur_ts='20251108220458'),
    dict(key='2021A', ts='20221205231239', sha1='IRKC72Q6G4PDFSAFDZOGN3UEHMC64A47',
         url=kentico('2021-Annual-Drug-Report-FINAL.aspx'),
         current=ASSET.format(guid='45710c74-a01a-48ba-997c-76243bba6953',
                              name='2021-Annual-Drug-Report-FINAL.pdf?language=en'), cur_ts='20251111025153'),
    dict(key='2022I', ts='20230720171112', sha1='2KPJXZBFMCLHMXFHR3NUSIJXQMOKZCI5',
         url=kentico('2022-Interim-Drug-Report-FINAL', s='s'),
         current=ASSET.format(guid='8f9b9058-ca83-49af-b420-4d652ef15b3e',
                              name='2022-Interim-Drug-Report-FINAL.pdf?language=en'), cur_ts='20251123052445'),
    dict(key='2022A', ts='20240217023822', sha1='W26SPEPPCF2J7M67DDNEKELHZPHW6Q57',
         url=kentico('2022-Annual-Drug-Report-FINAL', s='s'),
         current=ASSET.format(guid='cf47c16d-564d-4c61-8c56-9a009c8cf906', name='2022-Annual-Drug-Report-FINAL.pdf'),
         cur_ts='20260109001813'),
    dict(key='2023I', ts='20240709185555', sha1='OW3TAASRUCRSD36CBRUJJFR3AP7UKI4Z',
         url=kentico('2023-Interim-Drug-Report-FINAL', s='s'),
         current=ASSET.format(guid='e532a8a9-dc3a-4537-a7e6-760e41b582c2', name='2023-Interim-Drug-Report-FINAL.pdf'),
         cur_ts='20260109142311'),
    dict(key='2023A', ts='20251014011901', sha1='CPT7DOA2XIGLW5AXWNC2W62FE634JLTK',
         url=ASSET.format(guid='a9753cdc-2638-4754-8c51-d7e80e24b2e9',
                          name='2023-Annual-Drug-Report-FINAL.pdf?language=en'),
         note='same SHA-1 as the copy at the old URL .../Drugs-in-Deceased-Persons/2023-Annual-Drug-Report-FINAL.aspx '
              '(archived 2025-03-26)'),
    dict(key='2024I', ts='20251010181342', sha1='4Y3E454WAKSLUXAHYAI3BNCQKBKRXWF7',
         url=ASSET.format(guid='a9b5338c-79b3-449e-a63c-49c433684d03',
                          name='2024-Interim-Drug-Report-FINAL.pdf?language=en').replace('https:', 'http:')),
    dict(key='2024A', ts='20251107103356', sha1='4TYIL7JFFXSTVNMXC6EDQM6XTZTTQJG5',
         url=ASSET.format(guid='e40836c6-de78-4b77-9dd5-ec3e6ad5ed2d', name='2024-Annual-Drug-Report-FINAL.pdf')),
    dict(key='2025I', ts='20260517205333', sha1='NMRO5AZRHWLMBTKCMJN53IXR7W6GGQXX',
         url=ASSET.format(guid='470217e5-02a3-418c-ac29-d43cd0c44f2b', name='2025-MEC-Interim-Drug-Report-FINAL.pdf')),
]
for r in REPORTS:
    r.setdefault('version', 'current')
    r.setdefault('note', '')
    r.setdefault('current', '')
    r.setdefault('cur_ts', '')
    r['year'] = int(r['key'][:4])
    r['kind'] = 'annual' if r['key'].endswith('A') else 'interim'
    r['period'] = 'January-December' if r['kind'] == 'annual' else 'January-June'
    r['edition'] = f"{r['year']} {r['kind']}"
    if r['current'] and r['url'] == r['current']:
        r['current'] = ''
    if r['version'] == 'current':
        r['file'] = f"pdf/fl_mec_drug_report_{r['year']}_{r['kind']}.pdf"
    else:
        r['file'] = f"pdf/superseded/fl_mec_drug_report_{r['year']}_{r['kind']}__archived_{r['ts'][:8]}.pdf"
    if r['key'] in ('2023A', '2024I', '2024A', '2025I'):  # fetched from FDLE's current site itself
        r['current'], r['cur_ts'] = r['url'], r['ts']

# ---------------------------------------------------------------------------------------------
# Medical Examiner districts. Counties per district as listed in Fla. Admin. Code r. 11G-5.002 and on the
# district map page of every report (2001 report: 24 districts; Osceola moved from District 9 to the new
# District 25 with the 2016 data; the rule was amended to list District 25 effective 2018-08-15).
# ---------------------------------------------------------------------------------------------
DISTRICT_COUNTIES = OrderedDict([
    (1, ['Escambia', 'Okaloosa', 'Santa Rosa', 'Walton']),
    (2, ['Franklin', 'Gadsden', 'Jefferson', 'Leon', 'Liberty', 'Taylor', 'Wakulla']),
    (3, ['Columbia', 'Dixie', 'Hamilton', 'Lafayette', 'Madison', 'Suwannee']),
    (4, ['Clay', 'Duval', 'Nassau']),
    (5, ['Citrus', 'Hernando', 'Lake', 'Marion', 'Sumter']),
    (6, ['Pasco', 'Pinellas']),
    (7, ['Volusia']),
    (8, ['Alachua', 'Baker', 'Bradford', 'Gilchrist', 'Levy', 'Union']),
    (9, ['Orange', 'Osceola']),          # Osceola through the 2015 reports
    (10, ['Hardee', 'Highlands', 'Polk']),
    (11, ['Miami-Dade']),
    (12, ['DeSoto', 'Manatee', 'Sarasota']),
    (13, ['Hillsborough']),
    (14, ['Bay', 'Calhoun', 'Gulf', 'Holmes', 'Jackson', 'Washington']),
    (15, ['Palm Beach']),
    (16, ['Monroe']),
    (17, ['Broward']),
    (18, ['Brevard']),
    (19, ['Indian River', 'Martin', 'Okeechobee', 'St. Lucie']),
    (20, ['Collier']),
    (21, ['Glades', 'Hendry', 'Lee']),
    (22, ['Charlotte']),
    (23, ['Flagler', 'Putnam', 'St. Johns']),
    (24, ['Seminole']),
    (25, ['Osceola']),                   # from the 2016 interim report (2016 data) on
])
D25_FIRST_YEAR = 2016
FL_FIPS = {
    'Alachua': '12001', 'Baker': '12003', 'Bay': '12005', 'Bradford': '12007', 'Brevard': '12009',
    'Broward': '12011', 'Calhoun': '12013', 'Charlotte': '12015', 'Citrus': '12017', 'Clay': '12019',
    'Collier': '12021', 'Columbia': '12023', 'DeSoto': '12027', 'Dixie': '12029', 'Duval': '12031',
    'Escambia': '12033', 'Flagler': '12035', 'Franklin': '12037', 'Gadsden': '12039', 'Gilchrist': '12041',
    'Glades': '12043', 'Gulf': '12045', 'Hamilton': '12047', 'Hardee': '12049', 'Hendry': '12051',
    'Hernando': '12053', 'Highlands': '12055', 'Hillsborough': '12057', 'Holmes': '12059',
    'Indian River': '12061', 'Jackson': '12063', 'Jefferson': '12065', 'Lafayette': '12067', 'Lake': '12069',
    'Lee': '12071', 'Leon': '12073', 'Levy': '12075', 'Liberty': '12077', 'Madison': '12079',
    'Manatee': '12081', 'Marion': '12083', 'Martin': '12085', 'Miami-Dade': '12086', 'Monroe': '12087',
    'Nassau': '12089', 'Okaloosa': '12091', 'Okeechobee': '12093', 'Orange': '12095', 'Osceola': '12097',
    'Palm Beach': '12099', 'Pasco': '12101', 'Pinellas': '12103', 'Polk': '12105', 'Putnam': '12107',
    'St. Johns': '12109', 'St. Lucie': '12111', 'Santa Rosa': '12113', 'Sarasota': '12115',
    'Seminole': '12117', 'Sumter': '12119', 'Suwannee': '12121', 'Taylor': '12123', 'Union': '12125',
    'Volusia': '12127', 'Wakulla': '12129', 'Walton': '12131', 'Washington': '12133',
}
COUNTY_KEYS = {re.sub(r'[^a-z]', '', c.lower()): c for c in FL_FIPS}
COUNTY_KEYS['dade'] = 'Miami-Dade'

NUM = re.compile(r'^\d{1,3}(?:,\d{3})*$')


def log(*a):
    print(*a, flush=True)


def now_utc():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).strftime('%Y-%m-%dT%H:%M:%SZ')


def sha1_b32(b):
    return base64.b32encode(hashlib.sha1(b).digest()).decode()


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def write_bytes_if_changed(path, b):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_bytes() == b:
        return False
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_bytes(b)
    tmp.replace(path)
    return True


def csv_bytes(header, rows):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator='\n')
    w.writerow(header)
    for r in rows:
        w.writerow(['' if r.get(h) is None else r.get(h) for h in header])
    return buf.getvalue().encode('utf-8')


def read_csv(path):
    if not path.exists():
        return []
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------------------------------------
# 1. FETCH
# ---------------------------------------------------------------------------------------------
def fetch(url, tries=5):
    req = urllib.request.Request(url, headers={'User-Agent': UA})
    for i in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or i == tries - 1:
                raise
            log(f'    HTTP {e.code}; retry in {20 * (i + 1)} s')
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            if i == tries - 1:
                raise
            log(f'    {e}; retry in {20 * (i + 1)} s')
        time.sleep(20 * (i + 1))


def add_manual_reports():
    """Editions saved by hand (e.g. downloaded from FDLE in a browser) as pdf/fl_mec_drug_report_<year>_<kind>.pdf
    and not in REPORTS are included as current versions; their provenance is recorded as 'added by hand'."""
    known = {r['file'] for r in REPORTS}
    for p in sorted(PDF_DIR.glob('fl_mec_drug_report_*.pdf')):
        m = re.fullmatch(r'fl_mec_drug_report_(\d{4})_(annual|interim)\.pdf', p.name)
        rel = p.relative_to(OUT).as_posix()
        if not m or rel in known:
            continue
        b = p.read_bytes()
        year, kind = int(m.group(1)), m.group(2)
        REPORTS.append(dict(key=f'{year}{"A" if kind == "annual" else "I"}', ts='', url='', sha1=sha1_b32(b),
                            version='current', current='', cur_ts='', manual=True, year=year, kind=kind,
                            period='January-December' if kind == 'annual' else 'January-June',
                            edition=f'{year} {kind}', file=rel,
                            note='added by hand (not fetched by this script; provenance as recorded by whoever '
                                 'saved it)'))
        log(f'  [manual] {rel}')


def fetch_all(offline):
    old = {r['file']: r for r in read_csv(OUT / 'sources.csv')}
    rows, missing = [], []
    for r in REPORTS:
        path = OUT / r['file']
        if r.get('manual'):
            b = path.read_bytes()
            rows.append({'file': r['file'], 'report_edition': r['edition'], 'data_year': r['year'],
                         'edition_type': r['kind'], 'period': r['period'], 'version': r['version'],
                         'bytes': len(b), 'sha1_base32': r['sha1'], 'sha256': sha256_bytes(b),
                         'retrieved_utc': old.get(r['file'], {}).get('retrieved_utc', ''), 'note': r['note']})
            continue
        wb = WAYBACK.format(ts=r['ts'], url=r['url'])
        b = path.read_bytes() if path.exists() else None
        if b is not None and sha1_b32(b) == r['sha1']:
            prev = old.get(r['file'], {})
            retrieved = prev.get('retrieved_utc', '')
            if not retrieved:  # no log entry (e.g. an interrupted run): the file was written when downloaded
                retrieved = dt.datetime.fromtimestamp(path.stat().st_mtime, dt.timezone.utc).strftime(
                    '%Y-%m-%dT%H:%M:%SZ')
        elif offline:
            log(f'  [missing] {r["file"]} (offline)')
            missing.append(r['file'])
            continue
        else:
            log(f'  [get] {r["edition"]} ({r["version"]}) <- {wb}')
            _, b = fetch(wb)
            got = sha1_b32(b)
            if got != r['sha1']:
                raise SystemExit(f'SHA-1 mismatch for {r["file"]}: got {got}, expected {r["sha1"]} ({len(b)} bytes)')
            if not b.lstrip().startswith(b'%PDF') or b'%%EOF' not in b[-2048:]:
                raise SystemExit(f'{r["file"]}: not a complete PDF')
            write_bytes_if_changed(path, b)
            retrieved = now_utc()
            time.sleep(3)
        rows.append({
            'file': r['file'], 'report_edition': r['edition'], 'data_year': r['year'], 'edition_type': r['kind'],
            'period': r['period'], 'version': r['version'], 'fdle_url_archived': r['url'],
            'archive_capture_utc': dt.datetime.strptime(r['ts'], '%Y%m%d%H%M%S').strftime('%Y-%m-%dT%H:%M:%SZ'),
            'wayback_url': wb, 'fdle_current_site_url': r['current'],
            'current_site_capture_utc': (dt.datetime.strptime(r['cur_ts'], '%Y%m%d%H%M%S').strftime('%Y-%m-%dT%H:%M:%SZ')
                                         if r['cur_ts'] else ''),
            'bytes': len(b), 'sha1_base32': r['sha1'], 'sha256': sha256_bytes(b),
            'retrieved_utc': retrieved, 'note': r['note'],
        })
    return rows, missing


# ---------------------------------------------------------------------------------------------
# 2. PARSE
# ---------------------------------------------------------------------------------------------
def page_rows(page, ytol=3.0):
    """Words grouped into rows by vertical position, each row sorted left to right."""
    ws = page.extract_words(x_tolerance=1.5, y_tolerance=2, keep_blank_chars=False)
    ws.sort(key=lambda w: (w['top'], w['x0']))
    rows = []
    for w in ws:
        if rows and abs(w['top'] - rows[-1]['top']) <= ytol:
            rows[-1]['words'].append(w)
        else:
            rows.append({'top': w['top'], 'words': [w]})
    for r in rows:
        r['words'].sort(key=lambda w: w['x0'])
        r['text'] = ' '.join(w['text'] for w in r['words'])
    return rows, ws


def as_int(t):
    return int(t.rstrip('*').replace(',', ''))


def is_num(t):
    return bool(NUM.match(t.rstrip('*')))


def mid(w):
    return (w['x0'] + w['x1']) / 2


TITLE = re.compile(r'^(?P<drug>Fentanyl(?: Analogs?)?)\*? Deaths$', re.I)
# 'January - June 2019'; tolerant of text that pdfminer interleaves with the header (e.g. 'December 202D4ea ths')
PERIOD = re.compile(r'(June|December)\s*(\d)\D?(\d)\D?(\d)\D?(\d)', re.I)


def parse_district_table(rows, pageno):
    """A 'Fentanyl Deaths' / 'Fentanyl Analog(s) Deaths' page: 9 numbers per district row
    (all deaths with the drug: total, cause, present; drug only: ...; in combination: ...)."""
    title = next((r for r in rows[:4] if TITLE.match(r['text'].strip())), None)
    if title is None:
        return None
    drug = 'fentanyl_analog' if 'analog' in title['text'].lower() else 'fentanyl'
    head = next((r for r in rows if sum(w['text'] == 'Cause' for w in r['words']) == 3
                 and sum(w['text'] == 'Present' for w in r['words']) == 3), None)
    if head is None:
        return None
    cols = [mid(w) for w in head['words'] if w['text'] in ('Total', 'Cause', 'Present')]
    if len(cols) != 9:
        return None
    out = {'drug': drug, 'page': pageno, 'title': title['text'], 'districts': OrderedDict(), 'statewide': None,
           'problems': [], 'footnote': '', 'period': None}
    for r in rows:  # the subtitle, e.g. 'January - June 2019' (sometimes merged into a header row)
        if r['top'] > head['top']:
            break
        m = PERIOD.search(r['text'])
        if m:
            out['period'] = ('January-December' if m.group(1).lower().startswith('dec') else 'January-June',
                             int(''.join(m.groups()[1:])))
            break
    for r in rows:
        if r['top'] <= head['top']:
            continue
        ws = r['words']
        if r['text'].startswith('Statewide Total'):
            kind, name, start = 'statewide', 'Statewide Totals', 2
        elif is_num(ws[0]['text']) and ws[0]['x0'] < 100 and 1 <= as_int(ws[0]['text']) <= 25 and len(ws) > 3 \
                and not is_num(ws[1]['text']):
            kind, start = 'district', 1
            while start < len(ws) and not is_num(ws[start]['text']):
                start += 1
            name = ' '.join(w['text'] for w in ws[1:start])
        else:
            if r['text'].startswith('*'):
                out['footnote'] = r['text']
            continue
        vals = [None] * 9
        for w in ws[start:]:
            if not is_num(w['text']):
                out['problems'].append(f'p{pageno}: unexpected token {w["text"]!r} in row {r["text"]!r}')
                continue
            j = min(range(9), key=lambda k: abs(cols[k] - mid(w)))
            if vals[j] is not None:
                out['problems'].append(f'p{pageno}: two numbers in one column in row {r["text"]!r}')
            vals[j] = as_int(w['text'])
        if any(v is None for v in vals):
            out['problems'].append(f'p{pageno}: blank cell(s) in row {r["text"]!r}')
        if kind == 'statewide':
            out['statewide'] = vals
        else:
            d = as_int(ws[0]['text'])
            if d in out['districts']:
                out['problems'].append(f'p{pageno}: district {d} twice')
            out['districts'][d] = (name, vals)
    return out


SUMMARY_TITLE = re.compile(r'Summary of Drug', re.I)


def parse_summary(rows, words, pageno):
    """Fentanyl / Fentanyl Analogs rows of the statewide summary table -> {drug: (cause, present, total)}."""
    if not any(SUMMARY_TITLE.search(r['text']) for r in rows[:5]):
        return {}
    head = None
    for r in rows:
        low = [w['text'].lower() for w in r['words']]
        if any('cause' in t for t in low) and any('present' in t for t in low) and any('total' in t for t in low):
            head = r
            break
    if head is None:
        return {}
    hw = head['words']
    cause = next(w for w in hw if 'cause' in w['text'].lower())
    present = next((w for w in hw if 'present' in w['text'].lower() and w['x0'] > cause['x0']), None)
    if present is None:  # 2003-2005 layout: Total Occurrences | Cause | Present
        present = next(w for w in hw if 'present' in w['text'].lower())
    ti = next(i for i, w in enumerate(hw) if 'total' in w['text'].lower())
    tot = hw[ti]
    tot_x = mid(tot)
    if 'occurrences' not in tot['text'].lower() and ti + 1 < len(hw) and 'occurrences' in hw[ti + 1]['text'].lower():
        tot_x = (tot['x0'] + hw[ti + 1]['x1']) / 2
    cols = {'cause': mid(cause), 'present': mid(present), 'total': tot_x}
    left_edge = min(cols.values()) - 45
    # label lines: alphabetic words left of the number columns (skip rotated group labels at the far left)
    labels = []
    for r in rows:
        if r['top'] <= head['top']:
            continue
        lw = [w for w in r['words'] if w['x0'] >= 95 and w['x1'] < left_edge and re.search(r'[A-Za-z]', w['text'])]
        if lw:
            labels.append((r['top'] + 4, ' '.join(w['text'] for w in lw)))
    nums = [w for w in words if w['top'] > head['top'] + 4 and w['x0'] >= left_edge and is_num(w['text'])]
    found = {}
    for drug, pat in (('fentanyl', r'fentanyl'), ('fentanyl_analog', r'fentanyl analogs?')):
        lab = [y for y, t in labels if re.fullmatch(pat, re.sub(r'[\d*]+$', '', t.strip().lower()))]
        if not lab:
            continue
        y = lab[0]
        near = [w for w in nums if abs((w['top'] + w['bottom']) / 2 - y) <= 9]
        # keep only numbers whose nearest label line is this one
        near = [w for w in near if min(labels, key=lambda l: abs((w['top'] + w['bottom']) / 2 - l[0]))[0] == y]
        vals = {}
        for w in near:
            k = min(cols, key=lambda c: abs(cols[c] - mid(w)))
            vals[k] = as_int(w['text'])
        if set(vals) == {'cause', 'present', 'total'}:
            found[drug] = (vals['cause'], vals['present'], vals['total'], pageno)
    return found


def find_pdftotext():
    p = shutil.which('pdftotext')
    if p:
        return p
    for c in (Path.home() / 'AppData/Local/Programs/Git/mingw64/bin/pdftotext.exe',
              Path('C:/Program Files/Git/mingw64/bin/pdftotext.exe')):
        if c.exists():
            return str(c)
    return None


COVER = re.compile(r'(?<![A-Za-z])([A-Z][a-z]+(?:[ .-][A-Z][a-z]+)?)\s{0,3}\*\s?(\d{1,2})\b')
DHEAD = re.compile(r'(?i)^district[-_]?(\d+|[a-z]+(?:[-_][a-z]+)?)(?:\*coveredby)?$')
NUMWORDS = {'one': 1, 'two': 2, 'three': 3, 'four': 4, 'five': 5, 'six': 6, 'seven': 7, 'eight': 8, 'nine': 9,
            'ten': 10, 'eleven': 11, 'twelve': 12, 'thirteen': 13, 'fourteen': 14, 'fifteen': 15, 'sixteen': 16,
            'seventeen': 17, 'eighteen': 18, 'nineteen': 19, 'twenty': 20}


def front_matter(pdftotext, pdf, last=12):
    """pdftotext -layout text of pages 1..last (the district map is on page 5-11), one string per page."""
    if not pdftotext:
        return None
    res = subprocess.run([pdftotext, '-layout', '-f', '1', '-l', str(last), str(pdf), '-'],
                         capture_output=True, timeout=300)
    return res.stdout.decode('latin-1').split('\f')


def coverage_notes(txt):
    """County -> district whose medical examiner covers it ('*Covered by' notes on the map page)."""
    out = OrderedDict()
    for m in COVER.finditer(txt):
        k = re.sub(r'[^a-z]', '', m.group(1).lower())
        if k in COUNTY_KEYS:
            out[COUNTY_KEYS[k]] = int(m.group(2))
    return out


def district_number(s):
    s = s.lower().replace('_', '-')
    if s.isdigit():
        return int(s)
    if s.startswith('twenty-'):
        return 20 + NUMWORDS.get(s[7:], -100)
    return NUMWORDS.get(s)


def district_listing(txt):
    """County -> set of districts it is listed under in the map page's 'District N' columns. Cells are runs
    of text separated by 2+ spaces; letter-spaced text (2002-2005 maps) is read with the spaces removed."""
    cells = []
    for ln, line in enumerate(txt.splitlines()):
        for m in re.finditer(r'\S+(?: \S+)*', line):
            cells.append((ln, m.start(), m.group().replace(' ', '')))
    xs = sorted({x for _, x, c in cells if DHEAD.match(c)})
    groups = []
    for x in xs:
        if groups and x - groups[-1][-1] <= 6:
            groups[-1].append(x)
        else:
            groups.append([x])
    bands = [(g[0] - 2, groups[i + 1][0] - 1 if i + 1 < len(groups) else g[-1] + 25) for i, g in enumerate(groups)]
    out = defaultdict(set)
    for lo, hi in bands:
        cur = None
        for ln, x, c in sorted(cells):
            if not lo <= x <= hi:
                continue
            m = DHEAD.match(c)
            if m:
                cur = district_number(m.group(1))
                continue
            k = re.sub(r'[^a-z]', '', re.sub(r'\*.*$', '', c).lower())
            if cur and k in COUNTY_KEYS:
                out[COUNTY_KEYS[k]].add(cur)
    return dict(out)


def expected_listing(year):
    return {c: d for d, cs in DISTRICT_COUNTIES.items() for c in cs
            if not ((d == 25 and year < D25_FIRST_YEAR) or (d == 9 and c == 'Osceola' and year >= D25_FIRST_YEAR))}


HEAD_RE = re.compile(r'(?i)fentanyl|summary of drug')
SCAN_RE = re.compile(r'(?i)summary\s*of\s*drug|fentanyl\s+(?:analogs?\*?\s+)?deaths')


def candidate_pages(path):
    """Pages worth a full pdfplumber pass, found with a fast PyMuPDF text pre-scan (None if PyMuPDF is
    missing): pages mentioning the summary table or '<Fentanyl|Fentanyl Analog(s)> Deaths'."""
    try:
        import fitz  # PyMuPDF
    except ImportError:
        return None
    fitz.TOOLS.mupdf_display_errors(False)  # e.g. 'No default Layer config' warnings on harmless files
    want = set()
    with fitz.open(str(path)) as doc:
        for i, pg in enumerate(doc, 1):
            if SCAN_RE.search(pg.get_text()):
                want.add(i)
    return want


def parse_report(path, pdftotext):
    import pdfplumber
    res = {'tables': {}, 'summary': {}, 'pages': 0, 'coverage': None, 'map_page': None, 'listing': None,
           'listing_page': None, 'problems': []}
    front = front_matter(pdftotext, path)
    if front:
        for i, txt in enumerate(front, 1):
            flat = txt.replace(' ', '')
            if res['listing_page'] is None and 'Escambia' in flat and re.search(r'(?i)district', flat):
                lst = district_listing(txt)
                if len(lst) >= 60:  # the map page proper, not the table of contents
                    res['listing_page'], res['listing'] = i, lst
            if res['map_page'] is None and 'Covered' in txt:
                res['map_page'], res['coverage'] = i, coverage_notes(txt)
    want = candidate_pages(path)
    with pdfplumber.open(str(path)) as pdf:
        res['pages'] = len(pdf.pages)
        for i, page in enumerate(pdf.pages, 1):
            if want is not None:
                if i not in want:
                    continue
            elif i > 12:  # without PyMuPDF: beyond the front matter, only pages titled with fentanyl / summary
                head = page.crop((0, 0, page.width, min(page.height, 140))).extract_text() or ''
                if not HEAD_RE.search(head):
                    continue
            rows, words = page_rows(page)
            if not rows:
                continue
            t = parse_district_table(rows, i)
            if t:
                if t['drug'] in res['tables']:
                    res['problems'].append(f'second {t["drug"]} district table on p{i}')
                else:
                    res['tables'][t['drug']] = t
            for drug, v in parse_summary(rows, words, i).items():
                res['summary'].setdefault(drug, v)
    return res


# ---------------------------------------------------------------------------------------------
# 3. CHECK and 4. WRITE
# ---------------------------------------------------------------------------------------------
GROUPS = ['total', 'cause', 'present', 'only_total', 'only_cause', 'only_present',
          'comb_total', 'comb_cause', 'comb_present']


def check_table(t, year):
    probs = list(t['problems'])
    expect = set(range(1, 26 if year >= D25_FIRST_YEAR else 25))
    got = set(t['districts'])
    if got != expect:
        probs.append(f'districts missing {sorted(expect - got)} extra {sorted(got - expect)}')
    for d, (name, v) in t['districts'].items():
        if None in v:
            continue
        if v[0] != v[1] + v[2] or v[3] != v[4] + v[5] or v[6] != v[7] + v[8] \
                or v[0] != v[3] + v[6] or v[1] != v[4] + v[7] or v[2] != v[5] + v[8]:
            probs.append(f'district {d}: row does not add up {v}')
    sums = [sum((v[k] or 0) for _, v in t['districts'].values()) for k in range(9)]
    sw = t['statewide']
    if sw is None:
        probs.append('no Statewide Totals row')
        sum_ok = False
    else:
        sum_ok = sums == sw
        if not sum_ok:
            diffs = [f'{GROUPS[k]} {sums[k]} vs {sw[k]}' for k in range(9) if sums[k] != sw[k]]
            probs.append('district sum != printed statewide: ' + '; '.join(diffs))
    return sums, sum_ok, probs


def check_listings(parsed):
    """Each current edition's map-page county listing vs DISTRICT_COUNTIES -> [(edition, page, ok, detail)]."""
    out = []
    for r in sorted((x for x in REPORTS if x['version'] == 'current'), key=lambda x: (x['year'], x['kind'])):
        res = parsed.get((r['key'], 'current'))
        if not res or res['listing'] is None:
            out.append((r['edition'], None, False, 'listing not found (pdftotext missing or page not read)'))
            continue
        exp, got = expected_listing(r['year']), res['listing']
        diff = {c: sorted(got.get(c, [])) for c in exp if got.get(c) != {exp[c]}}
        extra = sorted(set(got) - set(exp))
        ok = not diff and not extra
        out.append((r['edition'], res['listing_page'], ok,
                    '' if ok else f'counties listed differently {diff}; unexpected {extra}'))
    return out


def compare_superseded(parsed):
    """Fentanyl / analog district tables (cell by cell) and summary rows: superseded version vs current."""
    out = []
    for r in REPORTS:
        if r['version'] == 'current':
            continue
        a, b = parsed.get((r['key'], 'current')), parsed.get((r['key'], r['version']))
        if not a or not b:
            continue
        for drug in ('fentanyl', 'fentanyl_analog'):
            ta, tb = a['tables'].get(drug), b['tables'].get(drug)
            if ta or tb:
                ok = ta is not None and tb is not None and ta['districts'] == tb['districts'] \
                    and ta['statewide'] == tb['statewide']
                out.append((r['edition'], drug, 'district table', ok, '' if ok else 'cells differ'))
            sa, sb = a['summary'].get(drug), b['summary'].get(drug)
            if sa or sb:
                ok = bool(sa and sb and sa[:3] == sb[:3])
                out.append((r['edition'], drug, 'summary row', ok,
                            '' if ok else f'superseded {sb and sb[:3]} vs current {sa and sa[:3]}'))
    return out


def canonical_names(parsed):
    c = defaultdict(Counter)
    for res in parsed.values():
        for t in res['tables'].values():
            for d, (name, _) in t['districts'].items():
                c[d][name] += 1
    return {d: cnt.most_common(1)[0][0] for d, cnt in c.items()}, c


def build(parsed, src_rows):
    by_key = {(r['key'], r['version']): r for r in REPORTS}
    canon, name_counts = canonical_names(parsed)
    district_rows, statewide_rows, checks = [], [], []
    for (key, version), res in parsed.items():
        r = by_key[(key, version)]
        tabs = res['tables']
        for drug in ('fentanyl', 'fentanyl_analog'):
            t, s = tabs.get(drug), res['summary'].get(drug)
            if t is None and s is None:
                continue
            row = {'data_year': r['year'], 'edition_type': r['kind'], 'period': r['period'],
                   'report_edition': r['edition'], 'version': version, 'drug': drug, 'source_file': r['file']}
            sprobs = []
            if s:
                row.update(summary_cause=s[0], summary_present=s[1], summary_total=s[2], summary_page=s[3])
                if s[2] != s[0] + s[1]:
                    sprobs.append(f'summary table: total {s[2]} != cause {s[0]} + present {s[1]}')
            if t:
                sums, sum_ok, probs = check_table(t, r['year'])
                probs = sprobs + probs
                if t['period'] != (r['period'], r['year']):
                    probs.append(f'table subtitle gives period {t["period"]}, expected {(r["period"], r["year"])}')
                sw = t['statewide'] or [None] * 9
                row.update(table_page=t['page'], n_district_rows=len(t['districts']),
                           printed_statewide_cause=sw[1], printed_statewide_present=sw[2], printed_statewide_total=sw[0],
                           district_sum_cause=sums[1], district_sum_present=sums[2], district_sum_total=sums[0],
                           districts_sum_to_printed='yes' if sum_ok else 'NO')
                if s:
                    match = (sw[1], sw[2], sw[0]) == s[:3]
                    row['printed_matches_summary'] = 'yes' if match else 'NO'
                    if not match:
                        probs.append(f'printed statewide {(sw[1], sw[2], sw[0])} != summary table {s[:3]}')
                else:
                    probs.append('no summary-table row found')
                row['problems'] = ' | '.join(probs)
                checks.append((r['edition'], version, drug, probs))
            if t is None and s:
                row['problems'] = ' | '.join(sprobs)
                if sprobs:
                    checks.append((r['edition'], version, drug + ' (summary only)', sprobs))
            statewide_rows.append(row)
        if version != 'current':
            continue
        ft, at = tabs.get('fentanyl'), tabs.get('fentanyl_analog')
        if ft is None:
            continue
        for d in sorted(ft['districts']):
            name, v = ft['districts'][d]
            out = {'data_year': r['year'], 'edition_type': r['kind'], 'period': r['period'],
                   'report_edition': r['edition'], 'me_district': d, 'me_district_name': canon.get(d, name),
                   'me_district_name_printed': name,
                   'fentanyl_cause': v[1], 'fentanyl_present': v[2], 'fentanyl_total': v[0],
                   'fentanyl_includes_analogs': 1 if r['year'] <= 2015 else 0,
                   'fentanyl_table_page': ft['page']}
            if at is not None and d in at['districts']:
                av = at['districts'][d][1]
                out.update(fentanyl_analog_cause=av[1], fentanyl_analog_present=av[2], fentanyl_analog_total=av[0],
                           analog_includes_4anpp=0 if '4-ANPP' in at['footnote'] else 1,
                           fentanyl_analog_table_page=at['page'])
            out['source_file'] = r['file']
            district_rows.append(out)
    kind_order = {'interim': 0, 'annual': 1}
    district_rows.sort(key=lambda x: (x['data_year'], kind_order[x['edition_type']], x['me_district']))
    statewide_rows.sort(key=lambda x: (x['data_year'], kind_order[x['edition_type']], x['version'] != 'current',
                                       x['drug']))
    return district_rows, statewide_rows, checks, canon, name_counts


def county_rows(parsed, canon):
    years = sorted({r['year'] for r in REPORTS})
    first, last = years[0], years[-1]
    # coverage notes by edition (current versions), compressed into runs
    cov_by_county = defaultdict(list)
    cov_rows = []
    order = sorted(((r['year'], 0 if r['kind'] == 'interim' else 1, r['key']) for r in REPORTS
                    if r['version'] == 'current'))
    for _, _, key in order:
        res = parsed.get((key, 'current'))
        r = next(x for x in REPORTS if x['key'] == key and x['version'] == 'current')
        cov = res['coverage'] if res else None
        if cov is None:
            continue
        for county, by in cov.items():
            home = 25 if county == 'Osceola' and r['year'] >= D25_FIRST_YEAR else \
                next(d for d, cs in DISTRICT_COUNTIES.items() if county in cs)
            cov_rows.append({'report_edition': r['edition'], 'data_year': r['year'], 'edition_type': r['kind'],
                             'county_name': county, 'county_fips': FL_FIPS[county], 'me_district': home,
                             'covered_by_district': by, 'map_page': res['map_page'], 'source_file': r['file']})
            cov_by_county[county].append((r['year'], r['edition'], by))
    # one row per district x county x period in which the assignment holds (only District 9 changes)
    periods = []
    for d, counties in DISTRICT_COUNTIES.items():
        for c in counties:
            if d == 9:
                periods.append((d, c, first, D25_FIRST_YEAR - 1, 2,
                                'District 9 = Orange + Osceola through the 2015 annual report'))
                if c == 'Orange':
                    periods.append((d, c, D25_FIRST_YEAR, last, 1,
                                    'District 9 = Orange only from the 2016 interim report on (Osceola split off as '
                                    'District 25)'))
            elif d == 25:
                periods.append((d, c, D25_FIRST_YEAR, last, 1,
                                'new district from the 2016 interim report (2016 data); Fla. Admin. Code r. '
                                '11G-5.002 lists it from 2018-08-15'))
            else:
                periods.append((d, c, first, last, len(counties), ''))
    rows = []
    for d, c, fy, ly, n, note in periods:
        runs, prev = [], None
        for y, e, by in cov_by_county.get(c, []):
            if not fy <= y <= ly:
                continue
            if prev and prev[1] == by:
                prev[2] = e
            else:
                prev = [e, by, e]
                runs.append(prev)
        cover = '; '.join(f'reports {a}' + (f' to {b}' if b != a else '') + f': covered by District {by}'
                          for a, by, b in runs)
        rows.append({'me_district': d, 'me_district_name': canon.get(d, ''), 'county_name': c,
                     'county_fips': FL_FIPS[c], 'first_report_year': fy, 'last_report_year': ly,
                     'counties_in_district': n, 'multi_county': 1 if n > 1 else 0,
                     'covering_me_office': cover, 'note': note})
    return rows, cov_rows


def write_manifest():
    lines = []
    for p in sorted(OUT.rglob('*')):
        rel = p.relative_to(OUT).as_posix()
        if p.is_file() and rel != 'MANIFEST.sha256' and not rel.endswith('.tmp'):
            lines.append(f'{sha256_bytes(p.read_bytes())}  {rel}')
    return write_bytes_if_changed(OUT / 'MANIFEST.sha256', ('\n'.join(lines) + '\n').encode('utf-8'))


def md_table(header, rows):
    s = '| ' + ' | '.join(header) + ' |\n|' + '---|' * len(header) + '\n'
    for r in rows:
        s += '| ' + ' | '.join(str(x) for x in r) + ' |\n'
    return s


def readme(src_rows, parsed, district_rows, statewide_rows, checks, canon, name_counts, cov_rows, tools):
    cur = [r for r in REPORTS if r['version'] == 'current']
    years = sorted({r['year'] for r in cur})
    pulled = sorted({s['retrieved_utc'][:10] for s in src_rows if s['retrieved_utc']})
    by_file = {s['file']: s for s in src_rows}
    built = dt.date.today().isoformat()
    fent_eds = sorted({(x['data_year'], x['edition_type']) for x in district_rows})
    ana_eds = sorted({(x['data_year'], x['edition_type']) for x in district_rows if x.get('fentanyl_analog_cause') != None
                      and x.get('fentanyl_analog_cause') != ''})
    kord = {'interim': 0, 'annual': 1}
    with_fent = sorted(((r['year'], r['kind']) for (k, v), res in parsed.items() if v == 'current'
                        for r in REPORTS if r['key'] == k and r['version'] == v and 'fentanyl' in res['summary']),
                       key=lambda e: (e[0], kord[e[1]]))
    first_fent = with_fent[0]
    fent_eds = sorted(fent_eds, key=lambda e: (e[0], kord[e[1]]))
    ana_eds = sorted(ana_eds, key=lambda e: (e[0], kord[e[1]]))
    pre_dist = [e for e in with_fent if (e[0], kord[e[1]]) < (fent_eds[0][0], kord[fent_eds[0][1]])]

    def ed(y, k):
        return f'{y} {k}'

    latest = max(cur, key=lambda r: (r['year'], kord[r['kind']]))

    # edition inventory
    inv = []
    for r in sorted(cur, key=lambda r: (r['year'], r['kind'] == 'annual')):
        res = parsed.get((r['key'], 'current'), {})
        tabs = res.get('tables', {}) if res else {}
        summ = res.get('summary', {}) if res else {}
        f = summ.get('fentanyl')
        a = summ.get('fentanyl_analog')
        s = by_file.get(r['file'], {})
        inv.append([r['edition'], f'`{Path(r["file"]).name}`', res.get('pages', '') if res else '',
                    f'{f[0]:,} / {f[1]:,}' if f else '-', f'{a[0]:,} / {a[1]:,}' if a else '-',
                    f'p{tabs["fentanyl"]["page"]}' if 'fentanyl' in tabs else '-',
                    f'p{tabs["fentanyl_analog"]["page"]}' if 'fentanyl_analog' in tabs else '-',
                    'yes' if r['current'] and r['cur_ts'] else '',
                    f'{int(s.get("bytes", 0)):,}' if s else '', f'`{s.get("sha256", "")[:16]}...`' if s else ''])
    sup = [r for r in REPORTS if r['version'] != 'current']
    # checks summary
    bad = [(e, v, d, p) for e, v, d, p in checks if p]
    n_tables = sum(1 for c in checks if not c[2].endswith('(summary only)'))
    names_var = {d: c for d, c in name_counts.items() if len(c) > 1}

    t = []
    t.append('# Florida Medical Examiners Commission drug reports: fentanyl by ME district\n')
    t.append(f'Built by `code/63_pull_florida_me.py` (run: `python -I code/63_pull_florida_me.py`; `--offline` '
             f'parses only the files already here). Last built {built}; PDFs retrieved {", ".join(pulled) or "-"}. '
             'Everything here is public. The PDFs are untrusted data: they are only read (pdfplumber for the '
             'tables, PyMuPDF for a quick page pre-scan, pdftotext for the map page), never executed.\n')
    t.append('**Report series.** *Drugs Identified in Deceased Persons by Florida Medical Examiners*, published by '
             'the Florida Department of Law Enforcement (FDLE) for the Medical Examiners Commission (MEC). Each year '
             'has an **interim** report (January-June) and an **annual** report (January-December). This folder '
             f'holds every edition from the first (2001 annual) to the latest archived ({latest["edition"]}): '
             f'{len(cur)} editions, {len(years)} data years ({years[0]}-{years[-1]}), plus {len(sup)} earlier '
             'versions of revised editions. FDLE\'s list of historical reports starts with the 2001 annual report '
             '(there is no 2001 interim report).' +
             (f' **The {latest["year"]} annual report is missing**: it was not in the Internet Archive on 2026-10-28, '
              'although press coverage on 2026-10-20 cites the MEC\'s 2025 annual drug report (annual reports come '
              'out about ten months after the year ends; the 2024 report is dated October 2025). To add it, download '
              f'it from FDLE in a browser, save it as `pdf/fl_mec_drug_report_{latest["year"]}_annual.pdf` and '
              're-run the script '
              '(any `pdf/fl_mec_drug_report_<year>_<annual|interim>.pdf` that is not in its list is parsed and '
              'included, recorded in `sources.csv` as added by hand).' if latest['kind'] == 'interim' else '') + '\n')
    t.append('## Files\n')
    t.append(md_table(['file', 'content'], [
        ['`fl_me_fentanyl_district_year.csv`', f'**the district panel**: one row per ME district x report edition with '
         f'a fentanyl district table ({len(fent_eds)} editions, {ed(*fent_eds[0])} to {ed(*fent_eds[-1])}; '
         f'{len(district_rows)} rows). Fentanyl cause / present / total; fentanyl analogs where the report has them '
         f'({ed(*ana_eds[0])} on)'],
        ['`fl_me_fentanyl_statewide.csv`', 'one row per edition x drug (fentanyl, fentanyl analogs): the statewide '
         'summary-table counts (from the first edition that lists fentanyl, '
         f'{ed(*first_fent)}), and for editions with a district table the printed "Statewide Totals" row, the sum '
         'of the district rows, and the checks'],
        ['`fl_me_district_counties.csv`', 'ME district -> county (name, 5-digit FIPS), with the report years each '
         'assignment holds, whether the district has several counties, and the "*Covered by" notes'],
        ['`fl_me_district_coverage.csv`', 'the "*Covered by" notes of every report\'s district map, long format: '
         'county, its district, and the district whose ME office covers it'],
        ['`sources.csv`', 'one row per PDF: FDLE URL as archived, Internet Archive capture and replay URL, FDLE '
         'current-site URL where known, bytes, SHA-1 (base32, = the archive\'s CDX digest), SHA-256, retrieval time'],
        ['`pdf/fl_mec_drug_report_<year>_<annual|interim>.pdf`', 'the reports, byte-for-byte as archived'],
        ['`pdf/superseded/*.pdf`', 'earlier versions of revised editions (see "Revised editions")'],
        ['`MANIFEST.sha256`', '`sha256  relative/path` for every file in this folder'],
    ]))
    t.append('\n## Sources and how the files were obtained\n')
    n_cur = sum(1 for r in cur if r['current'] and r['cur_ts'])
    t.append('FDLE has published the reports under three URL schemes: `http://www.fdle.state.fl.us/Content/getdoc/'
             '<guid>/<name>.aspx` (to about 2016; list page `.../Content/Medical-Examiners-Commission/Drugs-in-'
             'Deceased-Persons-Reports.aspx`), `https://www.fdle.state.fl.us/MEC/Publications-and-Forms/Documents/'
             'Drugs-in-Deceased-Persons/<name>` (about 2016 to 2025) and, since autumn 2025, a new CMS serving '
             '`https://www.fdle.state.fl.us/getContentAsset/<id>/<id>/<name>.pdf` (the old URLs redirect there). '
             'FDLE\'s Akamai edge answers non-browser clients with **HTTP 403** (checked 2026-10-28 from this '
             'machine, also for WebFetch), so this script does not request FDLE directly and does not imitate a '
             'browser. Every PDF is fetched from the **Internet Archive** (Wayback Machine) capture of FDLE\'s own '
             'URL, using the raw replay `https://web.archive.org/web/<timestamp>id_/<FDLE URL>`, and its SHA-1 is '
             f'checked against the archive\'s CDX digest. For the {n_cur} editions (2012 interim and 2016 interim '
             'on) whose file was also captured on FDLE\'s current site in 2025-26, the digest is identical: the file '
             'here is the one FDLE serves today (`sources.csv`: `fdle_current_site_url`, '
             '`current_site_capture_utc`).\n')
    t.append('Many captures are crawler-truncated (exactly 1,048,576 or 5,242,880 bytes, no `%%EOF`); each was '
             'checked to be a byte prefix of the complete file used here, so no other version is hidden behind '
             'them.\n')
    t.append('To verify against FDLE yourself, open the report list in a browser '
             '(https://www.fdle.state.fl.us/ -> Medical Examiners Commission -> Publications -> Drugs in Deceased '
             'Persons), download an edition and compare its SHA-256 with `sources.csv`.\n')
    t.append(md_table(['edition', 'file', 'pages', 'fentanyl cause / present (statewide)',
                       'analogs cause / present', 'fentanyl district table', 'analog district table',
                       'same file on FDLE now', 'bytes', 'sha256'], inv))
    t.append('\n**Exact URLs.** Each file was downloaded from `https://web.archive.org/web/<capture>id_/<FDLE URL>` '
             'with the capture and URL below (the `id_` flag returns the archived bytes unmodified). "FDLE now" is '
             'the URL on FDLE\'s current site whose archived copy has the same SHA-1.\n')
    t.append(md_table(['edition', 'version', 'capture', 'FDLE URL (as archived)', 'FDLE now'], [
        [r['edition'], r['version'], r['ts'] or '-', f'<{r["url"]}>' if r['url'] else 'added by hand',
         (f'<{r["current"]}>' if r['current'] and r['current'] != r['url'] else ('same' if r['current'] else ''))]
        for r in sorted(REPORTS, key=lambda r: (r['year'], r['kind'] == 'annual', r['version'] != 'current'))]))
    t.append('\n## Definitions\n')
    t.append('- **Cause vs present.** For every drug detected by toxicology, the medical examiner records whether '
             'the drug was a **cause** of death (after reviewing the evidence, autopsy and toxicology, the ME '
             'determines it played a causal role) or was merely **present** (detected but not causal). Each '
             'decedent counts once per drug, as either cause or present, so `total = cause + present` = deaths with '
             'the drug detected. Several drugs can be listed as causes of one death; counts are drug occurrences, '
             'not deaths, and do not add across drugs. The reports up to 2009 (and a few interim reports to 2012) '
             'also call the same split "lethal" / "non-lethal" in some tables and charts.\n'
             '- **District tables** ("Fentanyl Deaths", "Fentanyl Analog Deaths"): rows are the ME districts, '
             'columns are deaths with the drug (total, cause, present), deaths with that drug only, and deaths with '
             'it in combination with other drugs. The CSV keeps the first group; the other two are only used in the '
             'checks. Counts are by ME district (the reports have county maps for some drugs, but no county '
             'numbers).\n'
             f'- **Fentanyl** is reported from the {ed(*first_fent)} report on (the 2001 and 2002 reports do not '
             f'list it). Through the {ed(*pre_dist[-1])} report it appears only statewide (summary table and '
             f'charts); the first district table is in the **{ed(*fent_eds[0])}** report. **Up to and including 2015 the '
             'fentanyl counts include fentanyl analogs**: the 2015 and 2016 annual reports state that fentanyl '
             'occurrences before 2016 include the analogs, which are tracked separately from 2016 (in 2015 analogs '
             'were "not officially tracked"; some ME offices reported them voluntarily). Flagged by '
             '`fentanyl_includes_analogs = 1`.\n'
             f'- **Fentanyl analogs** are a separate drug from the {ed(*ana_eds[0])} report on, with their own '
             'district table. The category pools all analogs (acetyl fentanyl, furanyl fentanyl, carfentanil, '
             'fluorofentanyl, ...); a death with several analogs counts once. Carfentanil and the individual analogs '
             'appear only statewide (pie chart "Frequency of Occurrence of Fentanyl Analogs", from 2015) and have no '
             'district tables. From the 2016 interim to the 2021 annual report the category **includes 4-ANPP** '
             '(despropionyl fentanyl, a precursor and minor metabolite of illicit fentanyl; it was 17% of analog '
             'occurrences in January-June 2016 and 75% in 2021). **From the 2022 interim report on, the analog '
             'tables exclude 4-ANPP** (footnote "*Does not include 4-ANPP"). Flagged by `analog_includes_4anpp` '
             '(1 / 0); analog counts before and after 2022 are not comparable.\n'
             '- **Interim vs annual.** Interim rows count January-June deaths of the same year and are a subset of '
             'the annual counts: filter `edition_type == "annual"` for calendar years (2025 has only the interim).\n')
    t.append('\n## District panel coverage\n')
    t.append(md_table(['data year', 'interim (Jan-Jun)', 'annual (Jan-Dec)', 'districts', 'fentanyl includes analogs',
                       'analog columns'], [
        [y, 'fentanyl' + (' + analogs' if (y, 'interim') in ana_eds else '') if (y, 'interim') in fent_eds else '-',
         'fentanyl' + (' + analogs' if (y, 'annual') in ana_eds else '') if (y, 'annual') in fent_eds else
         ('not archived yet (see above)' if y == years[-1] else '-'),
         25 if y >= D25_FIRST_YEAR else 24, 'yes' if y <= 2015 else 'no',
         '-' if y < 2016 else ('incl. 4-ANPP' if y < 2022 else 'excl. 4-ANPP')]
        for y in sorted({e[0] for e in fent_eds})]))
    t.append(f'\nThe {len(pre_dist)} editions from {ed(*pre_dist[0])} to {ed(*pre_dist[-1])} report fentanyl only '
             'statewide; those counts are in `fl_me_fentanyl_statewide.csv` (with every later edition\'s statewide '
             'counts).\n')
    t.append('\n## Checks\n')
    t.append(f'For each of the {n_tables} district tables (current and superseded versions): the subtitle gives '
             'the edition\'s period and year, every district is present once (24 districts to 2015, 25 from 2016), '
             '`total = cause + present` and `only + combination = all` on every row, the district rows summed over '
             'all nine columns equal the printed "Statewide Totals" row, and that row equals the Fentanyl / '
             'Fentanyl Analogs row of the report\'s summary table. For every edition, the summary-table row '
             'satisfies `total = cause + present`. Independently of the script, all 571 district rows were '
             're-read with a second PDF engine (PyMuPDF words instead of pdfminer) on 2026-10-28 and matched '
             'cell for cell.\n')
    if bad:
        t.append('**Tables that fail a check:**\n')
        for e, v, d, p in bad:
            t.append(f'- {e} ({v}) {d}: ' + '; '.join(p))
        t.append('')
    else:
        t.append('**All tables pass**: in every edition the district rows add up exactly to the printed statewide '
                 'totals, and those equal the summary table.\n')
    comps = compare_superseded(parsed)
    if comps:
        same = [f'{e} {d} {what}' for e, d, what, ok, _ in comps if ok]
        diff = [f'{e} {d} {what} ({detail})' for e, d, what, ok, detail in comps if not ok]
        t.append('Superseded versions vs the current ones (fentanyl and analog counts only): '
                 + ('identical: ' + '; '.join(same) + '. ' if same else '')
                 + ('**different**: ' + '; '.join(diff) + '.' if diff else 'No differences.') + '\n')
    t.append('\n## Revised editions (pdf/superseded/)\n')
    t.append(md_table(['edition', 'file', 'archived', 'note'],
                      [[r['edition'], f'`{Path(r["file"]).name}`', r['ts'][:4] + '-' + r['ts'][4:6] + '-' + r['ts'][6:8],
                        r['note']] for r in sup]))
    t.append('\nThe current version of each of these editions is the later one (later PDF modification date, and '
             'the copy FDLE linked or still serves).\n')
    multi = [d for d, cs in DISTRICT_COUNTIES.items() if len(cs) > 1 and d != 9]
    single = [d for d, cs in DISTRICT_COUNTIES.items() if len(cs) == 1]
    t.append('\n## Medical Examiner districts\n')
    t.append('Florida has 24 ME districts through 2015 and 25 from 2016 (Fla. Admin. Code r. 11G-5.002; every '
             'report prints the district map with its counties). The assignment of counties to districts did not '
             'change between the 2001 report and the 2025 interim report except for **Osceola**, which was part of '
             'District 9 (Orlando) through the 2015 annual report and is reported as **District 25 (Kissimmee)** '
             'from the 2016 interim report on; District 9 is Orange alone from then. The rule was amended to list '
             'District 25 effective 2018-08-15 (history: "New 2-23-93, Amended 8-15-18"), after the reports had '
             f'started using it. Multi-county districts (number of counties): '
             + ', '.join(f'{d} ({len(cs)})' for d, cs in DISTRICT_COUNTIES.items() if len(cs) > 1 and d != 9)
             + f', and 9 (2) through 2015, i.e. {len(multi) + 1} of 24 districts through 2015 and {len(multi)} of 25 '
             f'from 2016; the single-county districts are ' + ', '.join(str(d) for d in single) + ' (and 9 from '
             f'2016). All {len(FL_FIPS)} counties are covered every year. FIPS codes: Miami-Dade is 12086 (the 2001 '
             'report calls it "Dade").\n')
    listings = check_listings(parsed)
    bad_l = [x for x in listings if not x[2]]
    t.append(f'**Check against the reports.** The script reads the county listing printed next to the district '
             f'map in every edition: {len(listings) - len(bad_l)} of {len(listings)} editions list exactly the '
             'assignments in `fl_me_district_counties.csv` for their year (Osceola under District 9 to 2015, under '
             'District 25 from 2016).' + (' Differences: ' + '; '.join(f'{e} (p{p}): {d}' for e, p, _, d in bad_l)
                                          if bad_l else '') + '\n')
    t.append('**Coverage ("*Covered by" on the map pages).** Some districts have no ME office of their own and are '
             'served by a neighbouring district\'s ME, but the reports still tabulate them as their own district '
             '(Districts 3, 24 and 25 have their own rows with their own counts). From the map pages (printed from '
             'the 2006 annual report on):\n')
    cov_sum = defaultdict(list)
    for x in cov_rows:
        cov_sum[(x['me_district'], x['county_name'])].append((x['report_edition'], x['covered_by_district']))
    lines = []
    for (d, c), evs in sorted(cov_sum.items()):
        runs, prev = [], None
        for e, by in evs:
            if prev and prev[1] == by:
                prev[2] = e
            else:
                prev = [e, by, e]
                runs.append(prev)
        lines.append(f'- District {d}, {c}: ' + '; '.join(f'covered by District {by} ({a}' +
                                                         (f' to {b})' if b != a else ')') for a, by, b in runs))
    t.append('\n'.join(lines) + '\n')
    t.append('Seminole is shown as covered by District 7 in the 2018 and 2020 interim maps but by District 5 in '
             'the 2018-2019 annual and 2019 interim maps; the interim map may simply not have been updated. These '
             'notes concern which office does the work, not where the deaths are counted.\n')
    if names_var:
        t.append('\nDistrict names as printed in the tables vary slightly; the CSVs use the most frequent form '
                 '(`me_district_name`) and keep the printed one (`me_district_name_printed`): ' +
                 '; '.join(f'{d}: ' + ' / '.join(f'"{n}" ({k})' for n, k in c.most_common())
                           for d, c in sorted(names_var.items())) + '.\n')
    t.append('\n## Caveats\n')
    t.append('- Counts are by the ME district that investigated the death, i.e. broadly by place of death (an ME '
             'has jurisdiction over deaths in the district\'s counties), not by the decedent\'s residence; the '
             'reports give no county counts. Districts 3, 24 and 25 are tabulated separately although another '
             'district\'s ME covers them.\n'
             '- The universe is deaths investigated by the medical examiners in which toxicology found at least one '
             'of the listed drugs; the drug list and laboratory scopes changed over time (analogs from 2016, 4-ANPP '
             'moved out of the analogs in 2022, xylazine added in 2022 with its own district tables, not extracted '
             'here). The reports note that analytical protocols differ between ME offices.\n'
             '- Fentanyl 2014-2015 includes analogs; analogs 2016-2021 include 4-ANPP, from 2022 they do not.\n'
             '- Interim reports leave out cases still pending at the deadline and are not revised when the annual '
             'report comes out; the recent interim reports say their data are subject to change. Use annual rows for '
             'full years.\n'
             '- Statewide series before the district tables: the 2007 annual report says that after the 2007 '
             'interim report a large district found it had unintentionally under-reported drug deaths, and warns '
             'that 2006 to 2007 increases may partly reflect the correction; the 2016 annual report says District '
             '15 (West Palm Beach) data for 2011 had been '
             'duplicated and corrects 2011 in its historical chart only (the 2011 counts here are as printed in the '
             '2011 reports); from 2010 offices had 180 days to submit data.\n'
             '- Edition revisions: 2009 annual (age tables of three other drugs), 2011 annual (percentages), 2020 '
             'annual (deaths-investigated total) were revised after publication; this folder uses the revised '
             'versions and keeps the originals. No revision changed a fentanyl or analog count.\n'
             '- The PDFs come from the Internet Archive, not from FDLE directly (FDLE refuses scripted downloads). '
             'Byte identity with FDLE\'s current files is established through the archive\'s SHA-1 digests of '
             f'captures of FDLE\'s current site ({n_cur} editions); for the other editions only FDLE\'s older URLs '
             'are archived, so whether FDLE still serves exactly these files was not verified.\n'
             f'- Tools used: {tools}.\n')
    return '\n'.join(t)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--offline', action='store_true', help='do not download; parse what is here')
    args = ap.parse_args()
    try:
        import pdfplumber  # noqa: F401
    except ImportError:
        raise SystemExit('needs pdfplumber (pip install pdfplumber)')
    OUT.mkdir(parents=True, exist_ok=True)
    SUP_DIR.mkdir(parents=True, exist_ok=True)

    log('[fetch]')
    add_manual_reports()
    src_rows, missing = fetch_all(args.offline)
    pdftotext = find_pdftotext()
    if not pdftotext:
        log('  pdftotext not found: the "*Covered by" notes are skipped')

    log('[parse]')
    parsed = {}
    for r in REPORTS:
        path = OUT / r['file']
        if not path.exists():
            continue
        res = parse_report(path, pdftotext)
        parsed[(r['key'], r['version'])] = res
        tabs = ', '.join(f'{k} p{v["page"]}' for k, v in res['tables'].items()) or '-'
        summ = ', '.join(f'{k} {v[0]}/{v[1]}/{v[2]} p{v[3]}' for k, v in res['summary'].items()) or '-'
        log(f'  {r["edition"]:<13} {r["version"]:<10} {res["pages"]:>3} pp  tables: {tabs:<34} '
            f'summary (cause/present/total): {summ}')
        for p in res['problems']:
            log(f'    problem: {p}')

    log('[check]')
    district_rows, statewide_rows, checks, canon, name_counts = build(parsed, src_rows)
    for e, v, d, p in checks:
        log(f'  {e:<13} {v:<10} {d:<16} ' + ('ok' if not p else 'PROBLEMS: ' + ' | '.join(p)))
    for e, d, what, ok, detail in compare_superseded(parsed):
        log(f'  {e} {d} {what}, superseded vs current: ' + ('identical' if ok else f'DIFFERENT ({detail})'))
    listings = check_listings(parsed)
    n_ok = sum(1 for x in listings if x[2])
    log(f'  district map county listings matching fl_me_district_counties.csv: {n_ok} of {len(listings)} editions')
    for e, p, ok, detail in listings:
        if not ok:
            log(f'    {e} (p{p}): {detail}')

    log('[write]')
    counties, cov_rows = county_rows(parsed, canon)
    hdr_d = ['data_year', 'edition_type', 'period', 'report_edition', 'me_district', 'me_district_name',
             'me_district_name_printed', 'fentanyl_cause', 'fentanyl_present', 'fentanyl_total',
             'fentanyl_analog_cause', 'fentanyl_analog_present', 'fentanyl_analog_total',
             'fentanyl_includes_analogs', 'analog_includes_4anpp', 'fentanyl_table_page', 'fentanyl_analog_table_page',
             'source_file']
    hdr_s = ['data_year', 'edition_type', 'period', 'report_edition', 'version', 'drug',
             'summary_cause', 'summary_present', 'summary_total', 'summary_page',
             'printed_statewide_cause', 'printed_statewide_present', 'printed_statewide_total',
             'district_sum_cause', 'district_sum_present', 'district_sum_total', 'n_district_rows', 'table_page',
             'districts_sum_to_printed', 'printed_matches_summary', 'problems', 'source_file']
    hdr_c = ['me_district', 'me_district_name', 'county_name', 'county_fips', 'first_report_year', 'last_report_year',
             'counties_in_district', 'multi_county', 'covering_me_office', 'note']
    hdr_v = ['report_edition', 'data_year', 'edition_type', 'county_name', 'county_fips', 'me_district',
             'covered_by_district', 'map_page', 'source_file']
    hdr_src = ['file', 'report_edition', 'data_year', 'edition_type', 'period', 'version', 'fdle_url_archived',
               'archive_capture_utc', 'wayback_url', 'fdle_current_site_url', 'current_site_capture_utc', 'bytes',
               'sha1_base32', 'sha256', 'retrieved_utc', 'note']
    outs = [('fl_me_fentanyl_district_year.csv', hdr_d, district_rows),
            ('fl_me_fentanyl_statewide.csv', hdr_s, statewide_rows),
            ('fl_me_district_counties.csv', hdr_c, counties),
            ('fl_me_district_coverage.csv', hdr_v, cov_rows),
            ('sources.csv', hdr_src, src_rows)]
    for name, hdr, rows in outs:
        ch = write_bytes_if_changed(OUT / name, csv_bytes(hdr, rows))
        log(f'  {name}: {len(rows)} rows{" (changed)" if ch else ""}')
    import pdfplumber
    tools = f'Python {sys.version.split()[0]}, pdfplumber {pdfplumber.__version__}'
    try:
        import fitz
        tools += f', PyMuPDF {fitz.VersionBind} (page pre-scan only)'
    except ImportError:
        pass
    if pdftotext:
        v = subprocess.run([pdftotext, '-v'], capture_output=True, timeout=30)
        vline = (v.stdout + v.stderr).decode('latin-1').strip().splitlines()
        tools += f', {vline[0] if vline else "pdftotext"} (map-page coverage notes only)'
    text = readme(src_rows, parsed, district_rows, statewide_rows, checks, canon, name_counts, cov_rows, tools)
    write_bytes_if_changed(OUT / 'README.md', text.encode('utf-8'))
    write_manifest()
    log(f'  README.md, MANIFEST.sha256 written to {OUT}')
    if missing:
        log(f'  {len(missing)} PDFs missing (offline): {", ".join(missing)}')


if __name__ == '__main__':
    main()
