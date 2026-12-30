#!/bin/sh
set -eu
python3 verify_all.py
python3 verify_independent.py
