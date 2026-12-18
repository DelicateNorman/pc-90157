"""Independent reconstruction by polynomial division and string inversion."""
from pathlib import Path
import json
from replaycross import check

if __name__=='__main__':
    check(24,json.loads(Path(__file__).with_name('cross48.json').read_text()))
