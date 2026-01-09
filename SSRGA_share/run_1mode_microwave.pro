pro run_1mode_microwave


temp_vector=[0.,-10.,-20.,-30.,-40.]

fname_suffix_vec=['89GHz', '166GHz','183GHz','325GHz']
freq_vec=[89., 166., 183., 325.]

for jj=0,n_elements(temp_vector)-1 do begin
  
  fname_suffix=fname_suffix_vec[j]+'_'+strtrim(string(fix(temp_vector[jj]+273.)),2)
  
single_scatter_look_up_calc_coarse_1mode_microwave,fname_suffix, freq_vector

endfor

end
