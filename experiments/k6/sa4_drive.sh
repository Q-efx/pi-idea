#!/usr/bin/env bash
# K6.sa4 driver (alias of sa4_chain.sh): run each named campaign to completion in chunks of
# <= 240 s per Python process; state is checkpointed in experiments/k6/sa4_ckpt/.
# Usage: experiments/k6/sa4_drive.sh <name> [<name> ...]   (optional SA4_GATE=2.5 load gate)
exec "$(dirname "$0")/sa4_chain.sh" "$@"
