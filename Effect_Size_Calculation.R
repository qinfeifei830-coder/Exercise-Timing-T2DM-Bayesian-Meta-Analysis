library(writexl)
library(readxl)
library(metafor)

my_data <- read_excel("Chronic1.xlsx",sheet = "Basal and Overall Glycemic Cont")

df_es <- escalc(
  measure = "SMD",
  m1i = int_mean, sd1i = int_sd, n1i = int_samplesize,
  m2i = con_mean, sd2i = con_sd, n2i = con_samplesize,
  data = my_data
)

write_xlsx(
  df_es ,
  path = "C:/Users/26069/Desktop/血糖贝叶斯/result1.xlsx"
)