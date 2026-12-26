#!/bin/sh
set -e
cd "$(dirname "$0")"
nice -n 10 python3 code/compute_T.py
nice -n 10 python3 code/verify_T.py
