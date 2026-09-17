#! /bin/sh
echo "###################################################"
echo "Checking hyperplane-split..."
echo "###################################################"
./test-hyperplane-split.pl "" || exit 1
./test-hyperplane-split.pl "--binary-cones" || exit 1
./test-hyperplane-split.pl "--simplicial-cones" || exit 1
./test-hyperplane-split.pl "--simplicial-cones --binary-cones" || exit 1
