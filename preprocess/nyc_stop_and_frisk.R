library(groundhog)
groundhog.library("
    dplyr
    parallel
    readr
    tidyr
    gridExtra
    scales
    xtable
    lubridate
    stringr
    boot
    ","2025-08-08")



base_path <- "./"
stop_and_frisk_data_path <- paste0(base_path, "data/source/sqf.RData")
census_pop_by_race_and_precinct_path <- paste0(base_path, "data/source/NYC_Blocks_2010CensusData_Plus_Precincts.csv")
input_data_path <- paste0(base_path, "data/input/")
cache_data_path <- paste0(base_path, "data/cache/")





read_in_stop_and_frisk_data <- function(){
  load(stop_and_frisk_data_path)
  stops = filter(stops, year >= 2008, year <= 2012)
  stops$suspect.race = as.character(stops$suspect.race) 
  stops$suspect.race = plyr::mapvalues(stops$suspect.race, 
                                       c('black', 'black hispanic', 'white', 'white hispanic'), 
                                       c('Black', 'Hispanic', 'White', 'Hispanic'))
  
  stops = filter(stops, suspect.race %in% c('Black', 'Hispanic', 'White')) %>%
    dplyr::rename(race = suspect.race, 
           location_variable = precinct)
  stops$location_variable = as.numeric(as.character(stops$location_variable))

  stops <- stops %>%
  filter(suspected.crime == 'cpw' & !is.na(suspected.crime))
  return(stops)
}



make_stop_and_frisk_dataframe = function(analysis_to_conduct, stops,
                                         white_population_counterfactual_perturbation = 1, 
                                         col_to_filter_on = NULL,
                                         filter_fxn = NULL, 
                                         filename = NULL, 
                                         column_to_use_as_placebo = NULL){
  
  
  #Creates the dataframes to analyze. Checked. 
  # analysis_to_conduct: either stop_decision or search_decision. search_decision refers to frisk model. 
  # white_population_counterfactual_perturbation: 1 by default. Robustness check for stop model. 
  # col_to_filter_on: if not NULL, apply filter_fxn to this column and only take stops returning TRUE. 
  # filename: the filename to save the data under. 
  # column_to_use_as_placebo: used to create a placebo dataset. 
  
  # Data source for stop dataset: 
  # https://fusiontables.google.com/DataSource?dsrcid=767562#rows:id=1
  # http://johnkeefe.net/nyc-police-precinct-and-census-data
  # http://www.census.gov/prod/cen2010/doc/pl94-171.pdf
  stopifnot(analysis_to_conduct %in% c('stop_decision', 'search_decision'))
  # make sure we're not running multiple weird tests at once. 
  stopifnot((!is.null(col_to_filter_on)) + 
              (!is.null(column_to_use_as_placebo)) + 
              (white_population_counterfactual_perturbation != 1) <= 1)
  
  
  # if we want to run the substratification analysis, filter dataset first. 
  # we make no other modifications to the pipeline.
  if(!is.null(col_to_filter_on)){ 
    message(sprintf("Filtering on column %s", col_to_filter_on))
    stops = stops[filter_fxn(stops[,col_to_filter_on]),]
  }
  
  # if we want to run placebo analysis, change race column to weekday or month. 
  if(!is.null(column_to_use_as_placebo)){
    message("Creating placebo dataset!")
    stopifnot(!is.null(filename))
    stops = add_placebo_column(stops, column_to_use_as_placebo)
  }
  
  # Now create the dataframe. 
  if(analysis_to_conduct == 'stop_decision'){
    if(white_population_counterfactual_perturbation != 1){
      message(sprintf("Perturbing the white population by %2.3f", white_population_counterfactual_perturbation))
    }
    census_pop_by_race_and_precinct = read_csv(census_pop_by_race_and_precinct_path) %>%
      group_by(precinct...2) %>% summarise(Hispanic = sum(P0020002), 
                                       White = sum(P0020005), 
                                       Black = sum(P0020006)) %>%
      mutate(White = White * white_population_counterfactual_perturbation) %>%
      gather(key = 'race', value = 'race_base_pop', Hispanic:Black) %>%
      dplyr::rename(location_variable = precinct...2)
    # compute summary stats for stops. 
    stops = stops %>% 
      mutate(stopped_because_suspected_weapon = (suspected.crime == 'cpw') & (!is.na(suspected.crime))) %>%
      group_by(location_variable, race) %>%
      summarise(num_stops = sum(stopped_because_suspected_weapon), 
                num_hits = sum(stopped_because_suspected_weapon & found.weapon)) %>% 
      ungroup()
    
    # if we're not using a placebo column, add the race 
    if(is.null(column_to_use_as_placebo)){
      stops = stops %>% 
      left_join(census_pop_by_race_and_precinct, by = c("location_variable", "race")) %>% 
      ungroup() 
    }else{ # otherwise, we just have a constant race base population. 
      stops$race_base_pop <- 1000
    }
    View(stops)
    #normalize race base pop
    stops = stops %>% 
      group_by(location_variable) %>% 
      mutate(total_pop_in_precinct = sum(race_base_pop), 
             base_population = race_base_pop / total_pop_in_precinct) %>% 
      ungroup() %>%
      arrange(location_variable, race) %>%
      mutate(stops_per_capita = num_stops / race_base_pop, 
             hit_rate = num_hits / num_stops) %>%
      filter(total_pop_in_precinct >= 1000)
  }else{
    stops = stops %>% 
      group_by(location_variable, race) %>%
      summarise(num_stops = n(), 
                num_stops = sum(frisked.bc.weapons), 
                num_hits = sum(frisked.bc.weapons & found.weapon)) %>% 
      ungroup() %>%
      mutate(search_rate = num_stops / num_stops, 
             hit_rate = num_hits / num_stops)
  }
  
  
  stops = filter(stops, location_variable != 22) # filter out central park b/c no good population data.
  stops = stops %>% mutate(location_variable = as.factor(location_variable))
  
  # change race column to a factor. If it is really race (not a placebo or something else) reorder levels. 
  if(is.null(column_to_use_as_placebo)){
    stops$race <- factor(stops$race, levels = c("White", "Black", "Hispanic"))
  }else{
    stops$race <- factor(stops$race)
  }
  
  if(is.null(filename)){
    if(analysis_to_conduct == 'stop_decision'){
      if(white_population_counterfactual_perturbation == 1){
        filename = 'nyc_stop.RData'
      }
    }
  }
  filename = paste0(input_data_path, filename)
  message(sprintf("Saving dataframe with %i rows to %s", nrow(stops), filename))
  save(stops, file = filename)
  message("Head of dataframe")
  print(head(stops %>% as.data.frame()))
  return(stops)
}


# Reduce the raw data to only year from 2008 to 2012 and CPW crime data,  Data record reduced from 2,727,462 to 723,553.
stops <- read_in_stop_and_frisk_data()

# Summarize the data per precinct per race, and calculate bias metrics such as stop 
make_stop_and_frisk_dataframe("stop_decision", stops)