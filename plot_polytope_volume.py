#!/usr/bin/env python3

# Note that this code was modified from the one used for plotting Fig 1G of 'Contribution of genome-scale metabolic modelling to niche theory'
# by A. Régimbeau, see https://doi.org/10.1111/ele.13954.

import sys
import numpy as np
import plotly.graph_objects as go
import os
from os.path import join, dirname, splitext, basename
from scipy.spatial import ConvexHull
from plotly.offline import plot
import argparse
from fractions import Fraction
import pathlib

def read_lrs_vrep( filename , decimals = 3 ):
    '''
    This function should return the array that is in the file:
*lrs:lrslib v.6.2 2016.3.28(64bit,lrsgmp.h gmp v.6.1)
*Copyright (C) 1995,2016, David Avis   avis@cs.mcgill.ca 
*Input taken from file vrep.ext
*volume
H-representation
begin
***** 5 rational
 0  0  0  0 -1 
..
end
*Pseudovolume= 54/45
*Totals: facets=2461 bases=30172
*Dictionary Cache: max size= 50 misses= 1411/30171   Tree Depth= 514
*lrs:lrslib v.6.2 2016.3.28(64bit,lrsgmp.h)
*89.485u 0.064s 121084Kb 0 flts 0 swaps 0 blks-in 1544 blks-out 
    '''
    with open(filename,'r') as f:
        lines = f.read().splitlines()
        first_line = 0
        is_first_line = (lines[first_line] == "V-representation")
        while not is_first_line:
            first_line+=1
            is_first_line = (lines[first_line] == "V-representation")
        last_line = len(lines) - 1
        is_last_line = (lines[last_line] == "end")
        while not is_last_line:
            last_line-=1
            is_last_line = (lines[last_line] == "end")

        used_lines = lines[first_line+1:last_line]
        # first line should have "begin"
        if used_lines[0] != "begin":
            print("warning not the expected format")
        # next line should have "***** 4 rational"
        component_number = used_lines[1].split()[1]
        if not component_number.isdigit():
            print("Error in trying to retrieve the number of component")
            return -1
        component_number = int(component_number)
        print("We are looking at a file of dimension ",component_number)
        # next lines should have the numbers
        line_number = len(used_lines) - 2
        np_vrep = np.zeros((line_number,component_number-1))
        for i in range(2,len(used_lines)):
            numbers = used_lines[i].split()
            # print(numbers)
            if numbers[0] == 0:
                # we do not keep axis
                continue
            for j in range(1,component_number):
                np_vrep[i-2,j-1] = float(round(Fraction(numbers[j]),decimals))
    return np_vrep

def read_legends( filename ):
    with open(filename,'r') as f:
        return f.read().splitlines()

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-l' ,
        help='legends file', type=pathlib.Path, default='')
    parser.add_argument('-d',
        help='directory to save image', type=pathlib.Path, default='')  
    parser.add_argument('niche_filename', 
        help='niche filename in lrs format')
    parser.add_argument('axis', nargs='*',
        help='axis', type=int)    

    args = parser.parse_args()
    axis = args.axis

    np_vrep = read_lrs_vrep(args.niche_filename)
    dir_name_vrep_file = dirname(args.niche_filename)

    # This is a trick as unique will sort along the first component, so that 
    # when plotting and adding the number of the points line wont cross
    raw_data = np.unique(np_vrep[:,axis],axis=0)
    print("We have " + str(raw_data.shape[0]) +" points")

    val_max = np.amax(raw_data, axis=0) 
    val_min = np.amin(raw_data, axis=0)

    if args.l:
        legends = read_legends(args.l)

    color_string = 'magma'	## /!\ adjust color palette


    ####### plot volume

    if len(axis) == 3:
        vol_hull = ConvexHull(raw_data, qhull_options='Q12' )
        # String option 'Q12' is to avoid an precision error
        vol_vertices = raw_data[vol_hull.vertices]
        
        grey = 'rgb(155,155,155)'

	## /!\ adjust or remove 'range' according to your data
        vol_layout ={'scene':{'xaxis':{'title':{'text': legends[0], 'font': {'size': 27, 'color': 'black'}}, 'backgroundcolor' : 'rgb(255,255,255)' , 'gridcolor' : grey , 'range': [-5.5, 0], 'tickfont': {'size': 16, 'color': 'black'}}, 
                              'yaxis':{'title':{'text': legends[1], 'font': {'size': 27, 'color': 'black'}}, 'backgroundcolor' : 'rgb(255,255,255)' , 'gridcolor' : grey , 'range': [-1.6, 0], 'tickfont': {'size': 16, 'color': 'black'}}, 
                              'zaxis':{'title':{'text': legends[2], 'font': {'size': 27, 'color': 'black'}}, 'backgroundcolor' : 'rgb(255,255,255)' , 'gridcolor' : grey , 'range': [0, 0.11], 'tickfont': {'size': 16, 'color': 'black'}},   
                              'camera' : 
                                  {'projection' : 
                                   {'type' : 'orthographic'},
                                    'eye' : { 'x' : -1,
                                              'y' : -3,
                                              'z' : 1.5}}},
                     'coloraxis': {'colorbar': {'tickfont': {'size': 16}}},               
                     'paper_bgcolor' : 'rgb(255,255,255)'}
    
        vol_plot = go.Figure(data = [ go.Mesh3d(
                                x = vol_vertices[:,0],
                                y = vol_vertices[:,1],
                                z = vol_vertices[:,2],
                                alphahull = 0,
                                intensity = vol_vertices[:,2],
                                colorscale = color_string,
                                opacity = 0.7, #NEW
                                colorbar = dict(
                                    tickfont = dict(size=22),
                                    len = 0.65
                                    ))],
                                layout = vol_layout)
        
        ## /!\ add edges on the 3D surface
        simplices_i = np.append(vol_hull.simplices, np.reshape(vol_hull.simplices[:,0], (vol_hull.simplices.shape[0],1)), axis=1)

        for i in simplices_i:
            vol_plot.add_trace(go.Scatter3d(x = raw_data[i,0],
                                            y = raw_data[i,1],
                                            z = raw_data[i,2],
                                            marker = {'size' : 0},
                                            line = {'color' : '#00f5d4', 'width' : 4},
                                            mode = 'lines'))

        ## /!\ add points
        selected_points = vol_hull.vertices

        ## /!\ marker style
        vol_marker=dict(symbol = 'circle',
                        size = 7,
                        #colorscale = 'magma',  
                        color = '#00f5d4',
                        line_color='black',
                        line_width= 4,
                        opacity = 0.8)
        
        vol_plot.add_trace(go.Scatter3d(x = raw_data[selected_points,0],
                                        y = raw_data[selected_points,1],
                                        z = raw_data[selected_points,2],
                                        text = selected_points,
                                        #textposition='none',
                                        mode = 'markers',
                                        marker = vol_marker))
        
        vol_plot.update_layout( scene = { 'camera' : 
                                         {'projection' : 
                                          {'type' : 'orthographic'},
                                          'eye' : { 'x' : -1,
                                                    'y' : -3,
                                                    'z' : 1.5}}})
        
    if args.d:
            
        dir_name = os.path.basename(os.path.dirname(args.niche_filename))
        #vol_plot.write_html(join(args.d , "vol_niche_" + dir_name + '.html'))
            
        ## /!\ download static plot
        vol_plot.write_image(join(args.d, "vol_niche_" + dir_name + "_highResolution.pdf"),
                format='pdf',
                width=3800,
                height=3800,
                scale=2)
                #engine='kaleido') #default, orca is deprecated

        vol_plot.write_image(join(args.d, "vol_niche_" + dir_name + ".svg"),
                format='svg',
                width=3800,
                height=3800,
                scale=2)        
