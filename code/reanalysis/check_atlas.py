from pathlib import Path
import json,shutil
from playwright.sync_api import sync_playwright
p=Path(__file__).resolve().parents[2];o=p/'code/results/reanalysis'
with sync_playwright() as pw:
 browser=pw.chromium.launch(headless=True,executable_path=shutil.which("chromium"));page=browser.new_page();errors=[];page.on('pageerror',lambda e:errors.append(str(e)));page.goto((o/'atlas.html').as_uri());page.wait_for_selector('#rows tr');initial=page.locator('#rows tr').count();assert initial==1219
 page.select_option('#onto','MA');assert page.locator('#rows tr').count()==250
 page.select_option('#cohort','12M');page.fill('#search','C57');filtered=page.locator('#rows tr').count();assert filtered>0
 for row in page.locator('#rows tr').all():
  cells=row.locator('td').all_text_contents();assert cells[0]=='MA' and cells[1]=='12M' and 'C57' in ' '.join(cells)
 with page.expect_download() as e:page.click('#download')
 e.value.save_as(o/'atlas_check_download.tsv');lines=(o/'atlas_check_download.tsv').read_text().splitlines();assert len(lines)==filtered+1;assert len(lines[0].split('\t'))==13;assert not errors
 browser.close();(o/'atlas_check.json').write_text(json.dumps(dict(initial_rows=initial,filtered_rows=filtered,download_rows=len(lines)-1,javascript_errors=errors),indent=2));print('Atlas filtering and download passed.')
