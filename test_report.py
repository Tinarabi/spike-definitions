"""Cross-check the reader-facing results against the saved results."""
import csv
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import sys
import unittest

HERE = Path(__file__).resolve().parent
REPORT = HERE / 'report'
PAGES = ('README.md', 'article.md', 'report/report.md', 'report/summary.md')


def rows(path):
    with (HERE / path).open() as stream:
        return list(csv.DictReader(stream))


def saved(path):
    return json.loads((HERE / path).read_text())


class LocalLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == 'a' and 'href' in dict(attrs):
            self.links.append(dict(attrs)['href'])


class Report(unittest.TestCase):
    def test_numbers_follow_from_results(self):
        subprocess.run([sys.executable, 'report/quoted.py', '--check'], cwd=HERE, check=True,
                       capture_output=True, text=True)

    def test_headlines(self):
        facts = saved('report/numbers.json')['numbers']
        keys = ('C6 minus 13.5 1 gate found', 'C6 minus 13.5 1 open found', 'window comparisons', 'mouse spikes')
        for path in PAGES:
            text = (HERE/path).read_text()
            for key in keys:
                self.assertIn(facts[key]['text'], text, f'{path}: {key}')

    def test_recorded_cell_is_not_called_labelled(self):
        for path in PAGES:
            self.assertIn('human labels', (HERE/path).read_text(), path)

    def test_suite_figure(self):
        cells = {c['id']: c['cells'] for c in saved('suite/table.json')['sealed']}
        figure = rows('report/data/10-suite.csv')
        self.assertEqual(len(figure), 21)
        for r in figure:
            for name, rule in (('gate', 'gate-global'), ('no_gate', 'open-global')):
                got = cells[r['condition']][f"offset {float(r['offset_mV']):+g} gain {float(r['gain']):g}|{rule}|slope"]
                # every accepted event that is not a false positive is a planted event found
                self.assertEqual((int(r['found_'+name]), int(r['artifacts_'+name])),
                                 (got['accepted'] - got['artifact_fp'] - got['other_fp'], got['artifact_fp']), r)

    def test_recorded_figure(self):
        sweeps = [s for s in saved('origins/measured.json')['sweeps'] if s['role'] == 'original']
        figure = rows('report/data/19-cell.csv')
        self.assertEqual(len(figure), 13)
        for r in figure:
            for key in ('voltage', 'slope'):
                self.assertEqual(int(r[key]), sum(s['offsets'][r['offset_mV']]['A'][key]['accepted'] for s in sweeps), r)

    def test_count_figure_matches_saved_sweep(self):
        figure = {float(r['shift_mV']): r for r in rows('report/data/07-counts.csv')}
        self.assertEqual((figure[0.0]['slope_gate'], figure[15.0]['slope_gate']), ('6', '7'))
        self.assertEqual({r['slope_no_gate'] for r in figure.values()}, {'7'})

    def test_links_and_figures(self):
        for path in [HERE/'README.md', HERE/'article.md', *REPORT.rglob('*.md')]:
            for link in re.findall(r'\]\(([^)#]+)\)', path.read_text()):
                if not link.startswith('http'):
                    self.assertTrue((path.parent/link).exists(), f'{path.name}: {link}')
        for path in REPORT.glob('*.html'):
            parser = LocalLinks()
            parser.feed(path.read_text())
            for link in parser.links:
                if not link.startswith(('http', '#', 'data:')):
                    self.assertTrue((path.parent/link.split('#')[0]).exists(), f'{path.name}: {link}')
        for path in (REPORT/'figures').glob('*.svg'):
            self.assertTrue(path.with_suffix('.png').is_file())
            if path.stem[0] != 'a':
                self.assertTrue(path.with_suffix('.excalidraw').is_file() or (REPORT/'data'/f'{path.stem}.csv').is_file())

    def test_article_figures_share_a_table(self):
        shown = ''.join((HERE/name).read_text() for name in ('article.md', 'README.md', 'report/summary.md'))
        for path in (REPORT/'figures').glob('a[0-9]*.svg'):
            name = path.stem[1:]
            self.assertTrue((REPORT/f'data/{name}.csv').exists(), path.name)
            self.assertIn(path.stem, shown)


if __name__ == '__main__':
    unittest.main()
