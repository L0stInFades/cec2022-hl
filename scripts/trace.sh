#!/usr/bin/env bash
executable="$PWD/build/${4:-hl}"
cd vendor/CEC2022/C-Code || exit 1
HL_TRACE=1 "$executable" "${2:-20}" "$1" "${5:-42}" "${3:-12345}" "${6:-50000}"
