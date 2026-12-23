#!/bin/bash
# the restart file of part 1 is the input of part 2 (20 more steps)
sed -e 's/PROJECT_NAME "part1"/PROJECT_NAME "part2"/' -e 's/^\( *STEPS\) .*/\1 20/' part1-1.restart > part2.inp
