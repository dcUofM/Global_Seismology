#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 20:47:41 2026

@author: dcastro
"""
import numpy as np


def Herglotz_Wiechert(target_idx,delta_deg, p_array, r0=6371 ,dx=0.0334906, show=True):
  
  delta_rad = np.deg2rad(delta_deg)
  
  p1 = p_array[target_idx]
  
  p_sub = p_array[: target_idx + 1]
  d_sub = delta_rad[:target_idx +1]
  
  dx_arr = np.diff(d_sub)
  if dx_arr.size > 0:
      dx = dx_arr[0]

  if show:
      print (f"dx: {dx:.6f}")
      print (f"P1: {p1} s/rad")
      print ("\nValues of cosh-1")
  
  x = np.maximum(p_sub / p1, 1.0)
  cosh = np.log(x + np.sqrt(x**2 - 1))
  
  if show:
      for i,values in enumerate(cosh):
          c=round(values,5)
          p=p_array[i]
          d=delta_deg[i]
          print(f"{d} , {p} , {c}")

  I = np.sum((cosh[:-1] + cosh[1:] ) * dx / 2 ) /np.pi
  r1 = r0 * np.exp(-I)
  v1 = r1 / p1
  depth = r0 - r1
  
  return I , r1 , v1 , depth
