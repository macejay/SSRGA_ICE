function ssrga_scattering_cross_section_integrand, theta_in

  common ssrga_scattering_cross_section, ssrga_scattering_cross_section_vector, theta_vector,scattering_cross_section
      
i=where(abs(theta_in-theta_vector) eq min(abs(theta_in-theta_vector)))
    
  return, ssrga_scattering_cross_section_vector[i]*sin(theta_in*!pi/180.)
  
end