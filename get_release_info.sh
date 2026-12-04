#!/bin/bash

# Outside a git checkout of cRacklet (an archive, or a copy inside another
# repository), git describes no repository or the wrong one.
if [ "$(git rev-parse --show-toplevel 2>/dev/null)" != "$(pwd -P)" ]; then
  echo "#include <string>"
  echo "std::string cR_release_info =  \" \\n \\"
  echo "Not built from a git checkout of cRacklet. \\n \\"
  echo "\\n \\"
  echo "-> More details about the version of cRacklet sources can be found in file Sources_info.cra. \\n \\"
  echo "\";"
  echo "#include <string>"
  echo "std::string cR_sources_info =  \" \\n \\"
  echo "\";"
  exit 0
fi

echo "#include <string>" 
echo "std::string cR_release_info =  \" \\n \\" 
echo "Remote origin info: \\n \\"
# Drop the credentials a remote URL can carry (https://user:token@host/...)
git config --get remote.origin.url | sed 's#://[^/]*@#://#' | sed 's/\\/bed/g' | sed 's/$/ \\n\\/'
git log origin/master -1 --pretty=fuller 2>/dev/null | sed 's/\\/bed/g' | sed 's/"/\\"/g' | sed 's/$/ \\n\\/'
echo "\\n \\"
echo "Local branch info: \\n \\"
git log -1 --pretty=fuller  | sed 's/\\/bed/g' | sed 's/"/\\"/g' | sed 's/$/ \\n\\/'
echo "\\n \\"
echo "Local branch status: \\n \\"
git status -uno  | sed 's/\\/bed/g' |  sed "s/\\\\/\\\\\\\\/" | sed s/\"/\\\\\"/g  | sed 's/$/ \\n \\/' | sed "s/\\\\\*/\\\\\\\\*/g" | sed "s/\\\\\//\\\\\\\\\//g" 
echo "\\n \\"
echo "\\n \\"
echo "-> More details about the version of cRacklet sources can be found in file Sources_info.cra. \\n \\"
echo "\";"
echo "#include <string>" 
echo "std::string cR_sources_info =  \" \\n \\" 
git diff | sed 's/\\/bed/g' |  sed "s/\\\\/\\\\\\\\/" | sed s/\"/\\\\\"/g  | sed 's/$/ \\n \\/' | sed "s/\\\\\*/\\\\\\\\*/g" | sed "s/\\\\\//\\\\\\\\\//g" 
echo "\";"
