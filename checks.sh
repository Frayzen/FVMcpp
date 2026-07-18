#!/bin/sh

amount_pragma=$(rg '#pragma once' src --count-matches | wc -l)
amount_hpp=$(find src -name "*.hpp" | wc -l)
if [ $amount_hpp -ne $amount_pragma ]; then
  echo "WRONG HPP$
fi
