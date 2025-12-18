## Logistic Regression DAGs
# Jun 16, 2024
# Explore conditional dependence of variables influencing Chinook salmon 
# survival

library(dagitty)

## MSF DAG


## original model crafted with SJ/KZ/JF
msf_dag <- dagitty('
dag {
  "fin damage" [pos="-0.032,1.122"]
  "fork length" [exposure,pos="-0.179,0.891"]
  "handling time" [exposure,pos="0.113,0.824"]
  "hook location" [pos="-0.246,1.232"]
  "hook size" [pos="-0.349,1.404"]
  "maturation stage" [pos="0.071,0.069"]
  "net use" [pos="-0.335,1.057"]
  "observed survival" [outcome,pos="0.467,1.071"]
  "scale loss" [pos="0.079,1.039"]
  "tagging date" [exposure,pos="-0.285,0.570"]
  "true survival" [latent,pos="0.279,1.077"]
  SST [exposure,pos="0.242,0.743"]
  condition [latent,pos="-0.088,0.591"]
  exploitation [exposure,pos="0.307,0.102"]
  eye [pos="-0.121,1.437"]
  injury [exposure,pos="0.123,1.258"]
  injury1 [pos="-0.095,1.264"]
  lipid [exposure,pos="0.443,0.574"]
  region [exposure,pos="0.425,0.191"]
  sex [exposure,pos="0.144,0.434"]
  stock [adjusted,pos="-0.579,0.420"]
  year [adjusted,pos="-0.230,-0.056"]
  "fin damage" -> injury
  "fork length" -> "fin damage"
  "fork length" -> "handling time"
  "fork length" -> "hook location"
  "fork length" -> "scale loss"
  "fork length" -> "true survival"
  "handling time" -> "true survival"
  "hook location" -> eye
  "hook location" -> injury1
  "hook size" -> "hook location"
  "hook size" -> eye
  "hook size" -> injury1
  "maturation stage" -> "fin damage"
  "maturation stage" -> "scale loss"
  "maturation stage" -> condition
  "maturation stage" -> sex
  "net use" -> "fin damage"
  "net use" -> "scale loss"
  "scale loss" -> injury
  "tagging date" -> "true survival"
  "tagging date" -> SST
  "tagging date" -> condition
  "true survival" -> "observed survival"
  SST -> "true survival"
  condition -> "fork length"
  condition -> lipid
  exploitation -> "true survival"
  eye -> injury
  injury -> "true survival"
  injury1 -> injury
  lipid -> "true survival"
  region -> "true survival"
  sex -> "true survival"
  stock -> "fork length"
  stock -> "tagging date"
  stock -> "true survival"
  stock -> lipid
  year -> "true survival"
  year -> condition
}
'
)


# updated model removing redundant nodes (e.g. hook location) and unidentifiable 
# nodes (i.e. maturation stage); latter will be inferred based on related 
# variables (region, year day and fork length)

msf_dag2 <- dagitty('
dag {
"fin damage" [exposure,pos="-0.032,1.122"]
"fork length" [exposure,pos="-0.211,0.887"]
"handling time" [exposure,pos="0.073,0.729"]
"hook size" [exposure,pos="-0.321,1.461"]
"net use" [exposure,pos="-0.335,1.057"]
"observed survival" [outcome,pos="0.280,1.432"]
"scale loss" [exposure,pos="0.042,1.042"]
"tagging date" [exposure,pos="-0.285,0.570"]
"true survival" [latent,pos="0.279,1.077"]
SST [exposure,pos="0.240,0.353"]
condition [latent,pos="-0.090,0.570"]
exploitation [exposure,pos="0.307,0.102"]
eye [exposure,pos="-0.134,1.489"]
hook_injury [exposure,pos="-0.084,1.280"]
lipid [exposure,pos="0.123,0.522"]
region [exposure,pos="0.424,0.319"]
stock [adjusted,pos="-0.579,0.420"]
year [adjusted,pos="-0.230,-0.056"]
"fin damage" -> "true survival"
"fork length" -> "fin damage"
"fork length" -> "handling time"
"fork length" -> "scale loss"
"fork length" -> "true survival"
"fork length" -> eye
"fork length" -> hook_injury
"handling time" -> "true survival"
"hook size" -> eye
"hook size" -> hook_injury
"net use" -> "fin damage"
"net use" -> "scale loss"
"scale loss" -> "true survival"
"tagging date" -> "true survival"
"tagging date" -> SST
"tagging date" -> condition
"true survival" -> "observed survival"
SST -> "true survival"
condition -> "fork length"
condition -> lipid
exploitation -> "true survival"
eye -> "true survival"
hook_injury -> "true survival"
lipid -> "true survival"
region -> "true survival"
region -> SST
stock -> "fork length"
stock -> "tagging date"
stock -> "true survival"
stock -> lipid
year -> "true survival"
year -> condition
}
'
)


## simplified model version
msf_dag_simple <- dagitty(
  '
  dag {
"fin damage" [exposure,pos="-0.032,1.122"]
"fork length" [exposure,pos="-0.199,0.868"]
"observed survival" [outcome,pos="0.280,1.432"]
"scale loss" [exposure,pos="0.042,1.042"]
"tagging date" [exposure,pos="-0.266,0.552"]
"true survival" [latent,pos="0.279,1.077"]
SST [exposure,pos="0.240,0.353"]
condition [latent,pos="-0.090,0.570"]
eye [exposure,pos="-0.134,1.489"]
hook_injury [exposure,pos="-0.084,1.280"]
lipid [exposure,pos="0.123,0.522"]
region_year [adjusted,pos="0.416,0.234"]
stock [adjusted,pos="-0.515,0.150"]
"fin damage" -> "true survival"
"fork length" -> "fin damage"
"fork length" -> "scale loss"
"fork length" -> "true survival"
"fork length" -> eye
"fork length" -> hook_injury
"scale loss" -> "true survival"
"tagging date" -> "true survival"
"tagging date" -> SST
"tagging date" -> condition
"true survival" -> "observed survival"
SST -> "true survival"
condition -> "fork length"
condition -> lipid
eye -> "true survival"
hook_injury -> "true survival"
lipid -> "true survival"
region_year -> "true survival"
region_year -> SST
stock -> "fork length"
stock -> "tagging date"
stock -> "true survival"
stock -> lipid
}
  '
)