library(vegan)
library(dplyr)
library(tidyr)

setwd("../path/to/output_minimo/doc_all_tsv/")

classif_DOC <- read.csv("../required/chem_dictionary_11DEC26.csv")
Pro_cells_N <- readRDS("../required/Pro_cells.rds")

mets_SL <- classif_DOC$met_id[classif_DOC$chem_classif == "SL"]
mets_SR <- classif_DOC$met_id[classif_DOC$chem_classif == "SR"]

fx_arcsinh <- function(x) {
  asinh(x/2) / log(10) }

fx_molec_to_biochem <- function(W, t, mu, c) {
  global_flux <- W * t * mu * c
  return(global_flux)
}

# tune these values according to desired units, atoms, and strain
DW <- 66e-15        # Cermak et al in gDW / cell for MED4
mu <- 12.011e-3     # g / mmol for carbon
c  <- 1e-15         # conversion factor from g to Gt

# data upload and preprocessing

temp <- list.files(pattern="*.tsv")

message("--- Initiated, ", length(temp), " flux files included ...\n" )

identifier <- strsplit(gsub("-raw\\.tsv$", "", temp), "-")
vctr_models <- sapply(identifier, function(coord) coord[1])
vctr_months <- sapply(identifier, function(coord) coord[3])
vctr_depths <- sapply(identifier, function(coord) coord[4])

depths <- unique(vctr_depths)
months <- unique(vctr_months)
models <- unique(vctr_models)

#Note: these are insights a posteriori from variance, st dev, pca:
metabolites_to_exclude <- c("NAD", "NADH", "NADP",  "NADPH", 
			    "Photon", "HCO3",
                            "Nicotinamide_D_ribonucleotide", 
                            "GMP", "GDP", "GTP",             
                            "Guanosine_3_5_bisdiphosphate",  
                            "Guanosine_3_diphosphate_5_triphosphate",  
                            "Dihydrolipoylprotein",          
                            "4_Phospho_L_aspartate",         
                            "O_Phospho_L_serine",            
                            "Thioredoxin_disulfide",         
                            "Precorrin_6Y",                  
                            "Digalactosyl_diacylglycerol",             #dismissed bc unclear C atoms, but 0 flux in every model anyway
                            #"Pyruvate",                               #PC1 MED4 & P-HM2 20%, if excluded P-HM2 20 is overestimated for C:L
                            "2_Isopropylmaleate",                      #PC1 P-HM2 20%
                            "2R_3S_3_Isopropylmalate",                 #dupl from 2_isopropulmaleate
                            "2S_2_Isopropyl_3_oxosuccinate",           #dupl "
                            "alpha_Isopropylmalate")                   #dupl "

data_summary       <- list()
data_summ_trfmd    <- list()
list_mx_filt_trfmd <- list()
list_mx_filt_raw   <- list()
list_mx_filt_Bij   <- list()
data_produc        <- list()
data_consum        <- list()
monthly_data_GtC   <- list()
yearly_data_GtC    <- list()

for (depth in depths) {
  
  message("\n\n--- Started at ", Sys.time())
  message("\n -- Processing Depth : ", depth)
  
  for (month in months) {
    
    message("\n --------- Month : ", month)
    
    master_slices_filtered <- list()
    
    for (model in models) {
      
      filenames <- temp[vctr_models == model & vctr_depths == depth & vctr_months == month]
      
      if (length(filenames) == 0) next 
      
      my_slices <- lapply(setNames(filenames, make.names(gsub("*-raw\\.tsv$", "", filenames))),
                          function(flux_file) {tryCatch(read.table(flux_file, header = TRUE, sep = "\t", dec = "."),
                                                        error = function(e) {
                                                          message("  [WARNING] Empty or corrupt file skipped: ", basename(flux_file))
                                                          return(NULL) })})
    
      my_slices <- my_slices[!sapply(my_slices, is.null)]

      slices_filtered <- list()
      
      for (i in seq_along(my_slices)) {
        
        slice <- my_slices[[i]]
        slice[, "value"][slice[, "value"] >= 1e6] <- NA 
        slice[is.na(slice)] <- 0
        slice$value_transformed <- fx_arcsinh(slice$value)
        slice_filtered <- slice[!(abs(slice$lat) > 40),]                 #28800 of 64000 rows
        
        slices_filtered[[i]] <- slice_filtered
      }
    
      names(slices_filtered) <- names(my_slices)
  
      rm(my_slices)
      gc()
      
      identifiers <- strsplit(names(slices_filtered), "\\.")
      metabolites <- sapply(identifiers, function(coord) coord[2])
      
      names(slices_filtered) <- metabolites
      master_slices_filtered[[model]] <- slices_filtered
    }
    
    rm(slices_filtered)
    gc()
    
    common_mets <- intersect(names(master_slices_filtered$MED4), names(master_slices_filtered$PHM2_b80))
    message("\n >> Intersection : ", length(common_mets), " metabolites considered across models \n")
    
    slices_fair <- lapply(master_slices_filtered, function(flux_data) {
      flux_data[names(flux_data) %in% common_mets]
    })
    
    rm(master_slices_filtered)
    gc()
    
    for (model in names(slices_fair)) {
      
      flux_data <- slices_fair[[model]]
      metabolites <- names(flux_data)
      coords_df <- flux_data[[metabolites[1]]][, c("lat", "lon")]
        
      coords_df$coords <- paste0("[", flux_data[[metabolites[1]]]$lat, ";", flux_data[[metabolites[1]]]$lon,"]")
        
      value_columns <- list()
      value_columns_transformed <- list()
        
      for (metabolite in metabolites) {
        flux_df <- flux_data[[metabolite]]
          
        value_col <- flux_df$value
        value_col_trf <- flux_df$value_transformed
          
        value_columns[[metabolite]] <- value_col
        value_columns_transformed[[metabolite]] <- value_col_trf
      }
        
      summary_df <- cbind(coords_df, do.call(cbind, value_columns))
      summary_df_transformed <- cbind(coords_df, do.call(cbind, value_columns_transformed))
        
      data_summary[[depth]][[month]][[model]] <- summary_df                     #this will be used for DOC sums
      data_summ_trfmd[[depth]][[month]][[model]] <- summary_df_transformed      #this will be used for dereplication
    }
    
    rm(slices_fair)
    gc()
    
    # dereplicating metabolic vectors using pseudo-log transformation
      
    for (model in names(data_summ_trfmd[[depth]][[month]])) {
      
      message("  ---- Model : ", model)
        
      trfmd_df <- data_summ_trfmd[[depth]][[month]][[model]]
      rownames(trfmd_df) <- trfmd_df$coords
      trfmd_df[4:ncol(trfmd_df)] <- round(trfmd_df[4:ncol(trfmd_df)] , 6)       #first three cols are: lat, lon, coords
        
      trfmd_df$sums <- rowSums(trfmd_df[4:ncol(trfmd_df)], na.rm = TRUE)        #we add col Sums at the ends
      trfmd_df <- trfmd_df[!trfmd_df$sums == 0, ]                               #19851 of 28800 rows
        
      na_or_zero_cols <- sapply(trfmd_df[4:(ncol(trfmd_df)-1)], function(x) {   #we dismiss col Sums at the end
        all(is.na(x) | x == 0, na.rm = TRUE)
      })
        
      dropped_cols <- names(na_or_zero_cols)[na_or_zero_cols]
      trfmd_df_filt <- trfmd_df[, !(names(trfmd_df) %in% dropped_cols)] 
      message("  > Dropped  : ", length(dropped_cols), " metabolites with all zeros or NAs")
      list_mx_filt_trfmd[[depth]][[month]][[model]] <- trfmd_df_filt
        
      # track duplicates and their representatives
      
      dup_logic <- duplicated(as.list(trfmd_df_filt))
      
      trfmd_df_filt <- trfmd_df_filt[, !dup_logic]
      message("  > Unique   : ", ncol(trfmd_df_filt)-4, " metabolites after dereplication") # fix message as we drop for PCA, not for summed DOC
        
      # variances
        
      col_variances <- apply(trfmd_df_filt[4:(ncol(trfmd_df_filt)-1)], 2, var, na.rm = TRUE)
      zero_var_cols <- names(col_variances[col_variances == 0 | is.na(col_variances)])
      message("  > Constant : ", length(zero_var_cols), " metabolites")
      if (length(zero_var_cols) != 0) print(zero_var_cols)
        
      trfmd_df_drpl <- trfmd_df_filt[, !(names(trfmd_df_filt) %in% zero_var_cols)]
        
      # standard deviation vs the range of the whole matrix
        
      num <- trfmd_df_drpl[4:(ncol(trfmd_df_drpl)-1)]
      sds <- apply(num, 2, sd, na.rm = TRUE) #mad, IQR
      rel_sd <- sds / diff(range(num, na.rm = TRUE))
        
      thresh <- 1e-6                                                                        # tune threshold
      low_var_cols <- names(rel_sd[rel_sd < thresh])   
      message("  > St. Dev. : ", length(low_var_cols), " metabolites with SD < ", thresh)
      if (length(low_var_cols) != 0) print(low_var_cols)                                    # we do not include this filter as these mets vary per model
    }
    
    # DOC Sums
      
    union_mets <- Reduce(union, lapply(list_mx_filt_trfmd[[depth]][[month]], names))        # we keep pseudolog insights
    met_cols <- union_mets[!union_mets %in% c("lat", "lon", "coords", "sums")]
    message("\n >> Union    : ", length(met_cols), " metabolites kept across models \n")    # we dismiss lat, lon, coords, sums
    
    doc_summed <- data.frame(row.names = met_cols)

    cells_px <- Pro_cells_N[[month]]
    cells_px$coords <- paste0("[", cells_px$lat, ";", cells_px$lon,"]")
    depth_col <- paste0(depth, "_px")                                                       # e.g., "D10_px", unless you want by mL, if so change "_px" to "_mL" 
      
    for (model in names(data_summary[[depth]][[month]])) {

      raw_mx <- data_summary[[depth]][[month]][[model]]
      rownames(raw_mx) <- raw_mx$coords
        
      raw_mx_filt <- raw_mx[, c(names(raw_mx)[1:3], intersect(names(raw_mx)[4:ncol(raw_mx)], union_mets))]  
      raw_mx_filt[is.na(raw_mx_filt)] <- 0

      raw_mx_filt <- left_join(raw_mx_filt, cells_px[c(depth_col, "coords")], by = "coords") 
      raw_mx_filt$B_ij <- raw_mx_filt[[depth_col]] * DW                                     # this is eq (3) 
      names(raw_mx_filt)[names(raw_mx_filt) == depth_col] <- "A_ij" 
      raw_mx_filt <- raw_mx_filt[!is.na(raw_mx_filt$A_ij), ]                                # 8162 pixels without cell abund, 20638 px kept
        
      list_mx_filt_raw[[depth]][[month]][[model]] <- raw_mx_filt

      raw_mx_filt_Bij <- raw_mx_filt[, met_cols] * raw_mx_filt$B_ij                         # this is eq (4) 
      raw_mx_filt_Bij <- cbind(raw_mx_filt[c("lat", "lon", "coords")], raw_mx_filt_Bij) 

      list_mx_filt_Bij[[depth]][[month]][[model]] <- raw_mx_filt_Bij 
    }
      
    # mk import and export mx
      
    for (model in names(list_mx_filt_Bij[[depth]][[month]])) {
        
      df <- list_mx_filt_Bij[[depth]][[month]][[model]]
        
      # cp data 
      export_matrix <- df
      import_matrix <- df
        
      # split data into consumed (imported) and produced (exported) metabolites
      export_matrix[, met_cols][export_matrix[, met_cols] < 0] <- 0                         # we keep only positives for secretion
      import_matrix[, met_cols][import_matrix[, met_cols] > 0] <- 0                         # we keep only negatives for consumption 
      import_matrix[, met_cols] <- abs(import_matrix[, met_cols])                           # and apply abs values 
        
      # compute total DOC
      import_matrix$import_total <- rowSums(import_matrix[, met_cols])
      export_matrix$export_total <- rowSums(export_matrix[, met_cols])
        
      # compute richness
      import_matrix$richness_import <- specnumber(import_matrix[, met_cols] > 0)
      export_matrix$richness_export <- specnumber(export_matrix[, met_cols] > 0)
        
      # compute alpha diversity
      import_matrix$shannon_import <- diversity(import_matrix[, met_cols], index = "shannon")
      export_matrix$shannon_export <- diversity(export_matrix[, met_cols], index = "shannon")
        
      # compute SL DOC
      cols_SL <- intersect(met_cols, mets_SL)
        
      if (length(cols_SL) > 0) {
          
        import_matrix$im_total_SL <- rowSums(import_matrix[, cols_SL, drop = FALSE], na.rm = TRUE)
        export_matrix$ex_total_SL <- rowSums(export_matrix[, cols_SL, drop = FALSE], na.rm = TRUE)
        
        import_matrix$richness_im_SL <- specnumber(import_matrix[, cols_SL] > 0)
        export_matrix$richness_ex_SL <- specnumber(export_matrix[, cols_SL] > 0)
        
        import_matrix$shannon_im_SL <- diversity(import_matrix[, cols_SL], index = "shannon")
        export_matrix$shannon_ex_SL <- diversity(export_matrix[, cols_SL], index = "shannon")
      } 
        
      # compute SR DOC
      cols_SR <- intersect(met_cols, mets_SR)
        
      if (length(cols_SR) > 0) {
          
        import_matrix$im_total_SR <- rowSums(import_matrix[, cols_SR, drop = FALSE], na.rm = TRUE)
        export_matrix$ex_total_SR <- rowSums(export_matrix[, cols_SR, drop = FALSE], na.rm = TRUE)
          
        import_matrix$richness_im_SR <- specnumber(import_matrix[, cols_SR] > 0)
        export_matrix$richness_ex_SR <- specnumber(export_matrix[, cols_SR] > 0)

        import_matrix$shannon_im_SR <- diversity(import_matrix[, cols_SR], index = "shannon")
        export_matrix$shannon_ex_SR <- diversity(export_matrix[, cols_SR], index = "shannon")
      } 
        
      # round data for avoiding precision errors
      import_matrix[met_cols] <- round(import_matrix[met_cols], 6)
      export_matrix[met_cols] <- round(export_matrix[met_cols], 6)
        
      data_produc[[depth]][[month]][[model]] <- export_matrix
      data_consum[[depth]][[month]][[model]] <- import_matrix
        
      # hotspots
          
      if (month %in% c("M5", "M11")) {
          
        mean_im <- mean(import_matrix$import_total[import_matrix$import_total > 0], na.rm = TRUE)
        mean_ex <- mean(export_matrix$export_total[export_matrix$export_total > 0], na.rm = TRUE)
          
        mean_im_SL <- mean(import_matrix$im_total_SL[import_matrix$im_total_SL > 0], na.rm = TRUE)
        mean_ex_SL <- mean(export_matrix$ex_total_SL[export_matrix$ex_total_SL > 0], na.rm = TRUE)
          
        mean_im_SR <- mean(import_matrix$im_total_SR[import_matrix$im_total_SR > 0], na.rm = TRUE)
        mean_ex_SR <- mean(export_matrix$ex_total_SR[export_matrix$ex_total_SR > 0], na.rm = TRUE)
          
        #df_high_export <- export_matrix[export_matrix$export_total > 2 * mean_ex, ] # check if maybe these are the hotspots you are looking for
        #df_high_import <- import_matrix[import_matrix$import_total > 2 * mean_im, ] # check if maybe these are the hotsposts you are looking for
          
        df_high_ex_SLSR <- export_matrix[export_matrix$ex_total_SR > 2 * mean_ex_SR | export_matrix$ex_total_SL > mean_ex_SL, ]
        df_high_im_SLSR <- import_matrix[import_matrix$im_total_SR > 2 * mean_im_SR | import_matrix$im_total_SL > mean_im_SL, ]
        
        message("Mean import SL ", model , " : ", round(mean_im_SL, 2), " | Hotspots identified : ", sum(import_matrix$im_total_SL > 2 * mean_im_SL))	
        message("Mean export SL ", model , " : ", round(mean_ex_SL, 2), " | Hotspots identified : ", sum(export_matrix$ex_total_SL > 2 * mean_ex_SL))
	message("Mean import SR ", model , " : ", round(mean_im_SR, 2), " | Hotspots identified : ", sum(import_matrix$im_total_SR > 2 * mean_im_SR))
	message("Mean export SR ", model , " : ", round(mean_ex_SR, 2), " | Hotspots identified : ", sum(export_matrix$ex_total_SR > 2 * mean_ex_SR))

	write.csv(df_high_ex_SLSR, paste0("Hotspots_SLSR__", model, "__", depth, "_", month, "__export_raw.csv"), row.names = FALSE)

        write.csv(df_high_im_SLSR, paste0("Hotspots_SLSR__", model, "__", depth, "_", month, "__import_raw.csv"), row.names = FALSE)  
      }
        
      sums_ex_df <- colSums(export_matrix[, met_cols])
      sums_im_df <- colSums(import_matrix[, met_cols])
        
      summed_df <- data.frame(
        sums_im_df,
        sums_ex_df,
        row.names = names(sums_im_df)) # metabolites
        
      colnames(summed_df) <- c(paste0(model, "_import"), paste0(model, "_export"))
      doc_summed <- cbind(doc_summed, summed_df)
    }
    
    message(" -- CSV files with import/export hotspots were saved as <", paste0("Hotspots__model__", depth, "_", month, "__XXport_raw.csv>") )
    
    write.csv(doc_summed, paste0("SummedDOC_byMet__", depth, "_", month, "__raw.csv"), row.names = T)
    message(" -- CSV file with DOC summed by metabolite was saved as <", paste0("SummedDOC_byMet__", depth, "_", month, "__raw.csv") )
    
    doc_weighted <- data.frame(model = character(0),
                               C_L = numeric(0),
                               C_SL = numeric(0),
                               C_SR = numeric(0),
                               P_L = numeric(0),
                               P_SL = numeric(0),
                               P_SR = numeric(0)) 
      
    for (model in names(data_produc[[depth]][[month]])) {
        
      df_c <- data_consum[[depth]][[month]][[model]]
      df_p <- data_produc[[depth]][[month]][[model]]
        
      # consumed
      df_c_long <- pivot_longer(df_c, 
                                cols = all_of(met_cols),
                                names_to = "met_id", 
                                values_to = "flux")
      
      df_c_long <- left_join(df_c_long, classif_DOC, by = "met_id") %>%
        filter(!met_id %in% metabolites_to_exclude)
        
      # produced
      df_p_long <- pivot_longer(df_p, 
                                cols = all_of(met_cols),  
                                names_to = "met_id", 
                                values_to = "flux")
      
      df_p_long <- left_join(df_p_long, classif_DOC, by = "met_id") %>%
        filter(!met_id %in% metabolites_to_exclude)
        
      # weight fluxes: multiply each flux by each met's C atom count
      df_c_long$flux_C <- df_c_long$flux * df_c_long$C_atoms
      df_p_long$flux_C <- df_p_long$flux * df_p_long$C_atoms
        
      # store weighted data
      doc_weighted <- rbind(doc_weighted, data.frame(
          model = model,
          C_L = sum(df_c_long$flux_C[df_c_long$chem_classif == "L"], na.rm = TRUE),
          C_SL = sum(df_c_long$flux_C[df_c_long$chem_classif == "SL"], na.rm = TRUE),
          C_SR = sum(df_c_long$flux_C[df_c_long$chem_classif == "SR"], na.rm = TRUE),
          P_L = sum(df_p_long$flux_C[df_p_long$chem_classif == "L"], na.rm = TRUE),
          P_SL = sum(df_p_long$flux_C[df_p_long$chem_classif == "SL"], na.rm = TRUE),
          P_SR = sum(df_p_long$flux_C[df_p_long$chem_classif == "SR"], na.rm = TRUE)
        ))
    }
      
    write.csv(doc_weighted, paste0("SummedDOC_byChem__", depth, "_", month, "__raw_weighted.csv"), row.names = F) 
    message(" -- CSV file with DOC summed by lability was saved as <", paste0("SummedDOC_byChem__", depth, "_", month, "__raw_weighted.csv") )

    rownames(doc_weighted) <- doc_weighted$model 
    doc_weighted <- doc_weighted[, -1, drop = FALSE] 

    h <- if (month == "M1") 672 else if (month %in% c("M3","M5","M8","M10")) 720 else 744             

    gflux <- fx_molec_to_biochem(W = as.matrix(doc_weighted), t = h, mu = mu, c = c)        # this is eq (5) 
    doc_global <- as.data.frame(gflux)               
    rownames(doc_global) <- rownames(doc_weighted)   
    colnames(doc_global) <- colnames(doc_weighted)   

    monthly_data_GtC[[depth]][[month]] <- doc_global 
  }

  yearly_data_GtC[[depth]] <- Reduce("+", monthly_data_GtC[[depth]])
  rownames(yearly_data_GtC[[depth]]) <- rownames(monthly_data_GtC[[depth]][[1]])
}

yearly_all_depths <- do.call(rbind, lapply(names(yearly_data_GtC), function(depth) {
  df <- yearly_data_GtC[[depth]]
  df$Depth <- depth          
  df$Model <- rownames(df)   
  df
}))

write.csv(yearly_all_depths, "yearly_global_GtC_all_depths.csv", row.names = FALSE)

# save processed data to disk
saveRDS(data_summary,       "data_summary.rds")
saveRDS(data_summ_trfmd,    "data_summ_trfmd.rds")
saveRDS(list_mx_filt_trfmd, "list_mx_filt_trfmd.rds")
saveRDS(list_mx_filt_raw,   "list_mx_filt_raw.rds")
saveRDS(list_mx_filt_Bij,   "list_mx_filt_Bij.rds") 
saveRDS(data_produc,        "data_produc.rds")
saveRDS(data_consum,        "data_consum.rds")
saveRDS(monthly_data_GtC,   "monthly_data_global.rds")  
saveRDS(yearly_data_GtC,    "yearly_data_global.rds")
message("\n\n--- All nested lists saved successfully as rds objects.")

message("--- Ended at ", Sys.time())
