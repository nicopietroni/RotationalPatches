#!/bin/bash

# Check if the number of arguments is correct
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <folder_name>"
    exit 1
fi

# Get folder name
folder_name="$1"

# Check if the folder exists
if [ ! -d "$folder_name" ]; then
    echo "Folder not found: $folder_name"
    exit 1
fi

# Find and process pairs of .obj and .ffield files in the folder
for obj_file in "$folder_name"/*.obj; do
    if [ -f "$obj_file" ]; then
        # Get the corresponding .ffield file
        ffield_file="${obj_file%.obj}.ffield"
        if [ -f "$ffield_file" ]; then
           echo "Processing $obj_file and $ffield_file"
           ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.02 batch -ortho -only_non_quad
           ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 batch -ortho -only_non_quad
           ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.1 batch -ortho -only_non_quad
           
           ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.02 batch -only_non_quad
           ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 batch -only_non_quad
           ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.1 batch -only_non_quad

           #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 batch -ortho -only_non_quad
           #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.02 batch -only_non_quad
           #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 batch -only_non_quad
           # ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.1 -only_non_quad -ortho batch
           # ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.1 -ortho batch
           #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 -only_non_quad batch
           # ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 batch
           # ./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 -ortho batch
           # ./rot_symm_deco "$obj_file"  -rot_err 0.05 batch
           # ./rot_symm_deco "$obj_file"  -rot_err 0.05 -ortho batch
            #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 -only_non_quad -ortho batch
            #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.05 -ortho batch
            #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.02 -only_non_quad batch
           # ./rot_symm_deco "$obj_file"  -rot_err 0.02 batch
           # ./rot_symm_deco "$obj_file"  -rot_err 0.02 -ortho batch
           
            #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.02 -only_non_quad -ortho batch
            #./rot_symm_deco "$obj_file" "$ffield_file" -rot_err 0.02 -ortho batch
            
            #./rot_symm_deco "$obj_file" -rot_err 0.1 -only_non_quad batch
            #./rot_symm_deco "$obj_file" -rot_err 0.1 batch
            #./rot_symm_deco "$obj_file" -rot_err 0.1 -only_non_quad -ortho batch
            #./rot_symm_deco "$obj_file" -rot_err 0.1 -ortho batch
            #./rot_symm_deco "$obj_file" -rot_err 0.05 -only_non_quad batch
            #./rot_symm_deco "$obj_file" -rot_err 0.05 batch
            #./rot_symm_deco "$obj_file" -rot_err 0.05 -only_non_quad -ortho batch
            #./rot_symm_deco "$obj_file" -rot_err 0.05 -ortho batch

            
            #echo "Processing $obj_file"
            #./rot_symm_deco "$obj_file" batch
        fi
    fi
done
