function refractive_index_mw_ice, freq

; freq is input in hz.

  ; refractive indices for solid ice for 183 GHz from Warren and Brandt 2008 Figure 6 and Hogan et al. 2017
  if abs(freq-183e9) lt 10.e9 then begin
    Re_eps1=1.78306
    Im_eps1=0.003862d
  endif

  ; refractive indices for solid ice for 166 GHz from Warren and Brandt 2008 Figure 6
  if abs(freq-166e9) lt 10.e9 then begin
    Re_eps1=1.78306
    Im_eps1=0.003d
  endif

  ; refractive indices for solid ice for 325 GHz from Warren and Brandt 2008 Figure 6
  if abs(freq-325e9) lt 10.e9 then begin
    Re_eps1=1.78306
    Im_eps1=0.007d
  endif

  ;from Warren and Brandt 2008 Figure 6 and Hogan et al. 2017
  if abs(freq-94e9) lt 10.e9 then begin
    Re_eps1=1.78306
    Im_eps1=0.0017394d
  endif
  ;from Warren and Brandt 2008 Figure 6
  if abs(freq-35e9) lt 5.e9 then begin  ; Ka
    Re_eps1=1.78306
    Im_eps1=0.00065
  endif
  ;from Warren and Brandt 2008 Figure 6
  if abs(freq-24e9) lt 5.e9 then begin  ; K
    Re_eps1=1.78306
    Im_eps1=0.00048
  endif
  ;from Warren and Brandt 2008 Figure 6
  if abs(freq-12e9) lt 4.e9 then begin  ; Ku 12 GHz
    Re_eps1=1.78306
    Im_eps1=0.00028
  endif
  ;from Warren and Brandt 2008 Figure 6
  if abs(freq-10e9) lt 2.e9 then begin  ; x
    Re_eps1=1.78306
    Im_eps1=0.00028
  endif
  ;from Warren and Brandt 2008 Figure 6
  if abs(freq-6e9) lt 2.e9 then begin  ; c
    Re_eps1=1.78306
    Im_eps1=0.00015
  endif

  ;from Warren and Brandt 2008 Figure 6
  if abs(freq) lt 4.e9 then begin  ; s
    Re_eps1=1.78306
    Im_eps1=0.0001
  endif
  
  return, [Re_eps1,Im_eps1]
  end