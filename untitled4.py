import numpy as np
import matplotlib.pyplot as plt
import importlib.util
import os
import random
# Load the Lumapi module dynamically
spec = importlib.util.spec_from_file_location("lumapi", r"C:\\Program Files\\Lumerical\\v222\api\\python\\Lumapi.py")
lumapi = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lumapi)

# Add the directory containing the Lumerical API DLLs to the system path
dll_dir = r"C:\\Program Files\\Lumerical\\v222\\api\\python"
os.add_dll_directory(dll_dir)

# Genetic Algorithm parameters
population_size = 2
mutation_rate = 0.1
num_generations = 2

def run_simulation(index, x, y, z):
    # Create an instance of the FDTD class
    fdtd = lumapi.FDTD()

    WL_Start = 2400e-9
    WL_Stop = 2800e-9
    # FDTD Region
    fdtd.addfdtd();
    fdtd.set("x", -10766.6e-9)
    fdtd.set("x span", 4759.39e-9)
    fdtd.set("y", -960.776e-9)
    fdtd.set("y span", 4372.69e-9)
    fdtd.set("z", 597.5e-9)
    fdtd.set("dimension", "2D")
    fdtd.set("simulation time", 3000e-15)
    fdtd.set("mesh type", "uniform")
    fdtd.set("dx", 20e-9)
    fdtd.set("dy", 20e-9)

    # Source
    fdtd.addmode();
    fdtd.set("x", -12432e-9)
    # fdtd.set("x span", 0.0)
    fdtd.set("y", 210.5e-9)
    fdtd.set("y span", 1334e-9)
    fdtd.set("z", 598e-9)
    fdtd.set("z span", 3096e-9)
    fdtd.set("injection axis", "x")
    fdtd.set("wavelength start", WL_Start)
    fdtd.set("wavelength stop", WL_Stop)
    # fdtd.set("mode selection", "user select")

    # Monitor
    fdtd.addpower();
    fdtd.set("name", "field_profile2")
    fdtd.set("simulation type", "2D Z-normal")
    fdtd.set("monitor type", 3)  # linear y
    fdtd.set("x", -9200e-9)
    # fdtd.set("x span",0);
    fdtd.set("y", 245e-9)
    fdtd.set("y span", 1402e-9)
    fdtd.set("z", 598e-9)
    fdtd.setglobalmonitor("frequency points", 200)

    # Add material
    mymaterial = fdtd.addmaterial("(n,k) Material")
    fdtd.setmaterial(mymaterial, "name", "Core")
    fdtd.setmaterial("Core", "Refractive Index", index)
    fdtd.setmaterial("Core", "Imaginary Refractive Index", 0)

   
    fdtd.addrect();
    fdtd.set("name", "substrate")
    fdtd.set("x", -18962.4e-9)
    fdtd.set("x span", 201734e-9)
    fdtd.set("y", -19757.3e-9)
    fdtd.set("y span", 148968e-9)
    fdtd.set("z", -833e-9)
    fdtd.set("z span", 3014e-9)
    fdtd.set("material", "Ag (Silver) - Palik (1-10um)")
    fdtd.set("override mesh order from material database", 1)
    fdtd.set("mesh order", 4)
    
    fdtd.addrect();
    fdtd.set("name", "waveguide")
    fdtd.set("x", -17943e-9)
    fdtd.set("x span", 212055e-9)
    fdtd.set("y", 350e-9)
    fdtd.set("y span", 450e-9)
    fdtd.set("z", 200e-9)
    fdtd.set("z span", 950e-9)
    fdtd.set("material", "Core")
    fdtd.set("override mesh order from material database", 1)
    fdtd.set("mesh order", 3)
    
    
    fdtd.addcircle();
    fdtd.set("name", "Circle");
    fdtd.set("x", -10699e-9);
    fdtd.set("y", -1285e-9);
    fdtd.set("radius", 1400e-9);
    fdtd.set("z", 200e-9);
    fdtd.set("z span", 980e-9);
    fdtd.set("material", "Core")
    fdtd.set("override mesh order from material database", 1)
    fdtd.set("mesh order", 3)

    fdtd.addcircle();
    fdtd.set("name", "Core")
    fdtd.set("x", -10699e-9) 
    fdtd.set("y", -1285e-9)
    fdtd.set("z", 272e-9)
    fdtd.set("z span", 1124e-9);
    fdtd.set("radius",x*1e-9);
    fdtd.set("make ellipsoid", 1)
    fdtd.set("radius 2",y*1e-9);
    fdtd.set("material", "Si (Silicon) - Palik")
    fdtd.set("override mesh order from material database", 1)
    fdtd.set("mesh order", 2)
    fdtd.set("first axis", "z")
    fdtd.set("rotation 1",z)




    # ... (All the code adding the structures and setting their materials)

    fdtd.save("Ring Resonator.fsp")
    fdtd.run()

    T = fdtd.getresult("field_profile2", "T")
    Lambda = T['lambda']
    Lambda = Lambda[:, 0]
    t = T['T']

    return Lambda, t


def objective_function(x, y, z):
    indices = [1.33, 1.36]
    results = {}

    for index in indices:
        # Set the refractive index
        Lambda, t = run_simulation(index, x, y, z)
        results[index] = {'Lambda': Lambda, 't': t}

    for index in indices:
        Lambda = results[index]['Lambda']
        t = results[index]['t']

        mask_below_02 = np.where(t < 0.2)
        trans_below_02 = t[mask_below_02]
        indices_below_02 = mask_below_02[0]

    # Create lists to store the wavelengths
    wavelengths_133 = []
    wavelengths_136 = []

   
    for index in indices:
        Lambda = results[index]['Lambda']
        t = results[index]['t']

        mask_below_02 = np.where(t < 0.2)
        trans_below_02 = t[mask_below_02]
        indices_below_02 = mask_below_02[0]

        if len(indices_below_02) == 0:
            print("No transmission below 0.2")
            continue

        prev_index = indices_below_02[0]
        filtered_indices = [prev_index]
        filtered_transmissions = [trans_below_02[0]]
        filtered_wavelengths = [Lambda[prev_index]]

        for i, current_index in enumerate(indices_below_02[1:], 1):
            if current_index - prev_index >= 15:
                filtered_indices.append(current_index)
                filtered_transmissions.append(trans_below_02[i])
                filtered_wavelengths.append(Lambda[current_index])
                prev_index = current_index

        wavelength_counter = 1
        for i, transmission in enumerate(filtered_transmissions):

            wavelength_counter += 1

            # Append the wavelengths to the appropriate list
            if index == 1.33:
                wavelengths_133.append(filtered_wavelengths[i])
            elif index == 1.36:
                wavelengths_136.append(filtered_wavelengths[i])

        # print("\n")
        print("Transmission values below 0.2:", trans_below_02)
        print(f"Generation {generation+1}:")
        for individual in population:
            x, y, z = individual
            print(f"x = {x}, y = {y}, z = {z}")
       


    # Calculate the maximum difference and sensitivity
    if wavelengths_133 and wavelengths_136:
       max_difference = max(abs(wavelengths_136[i] - wavelengths_133[i]) for i in range(min(len(wavelengths_133), len(wavelengths_136))))

       sensitivity = max_difference / 0.03
       if sensitivity > 2*1e-6:
          return 0 # Very low fitness score
       else:
           print("sensitivity:", sensitivity)
           return sensitivity
           
    else:
    # Handle the case when one or both lists are empty
         return 0  # Or any other appropriate value
  



def generate_initial_population(size):
    population = []
    for _ in range(size):
        x = random.uniform(400, 700)
        y = random.uniform(400, 700)
        z = random.uniform(0, 180) 
        population.append((x, y, z))
    return population


def calculate_fitness(population):
    fitness_scores = []
    for individual in population:
        x, y, z = individual
        fitness_scores.append(objective_function(x, y, z))
    return fitness_scores


def tournament_selection(population, fitness_scores):
    tournament_size = 5
    selected_parents = []
    for _ in range(len(population)):
        tournament = random.sample(range(len(population)), min(tournament_size, len(population)))
        selected_parent = tournament[0]
        for contestant in tournament[1:]:
            if fitness_scores[contestant] > fitness_scores[selected_parent]:
                selected_parent = contestant
        selected_parents.append(population[selected_parent])
    return selected_parents

def crossover(parents):
    offspring = []
    num_parents = len(parents)
    for i in range(0, num_parents - 1, 2):
        parent1 = parents[i]
        parent2 = parents[i + 1]
        offspring.append(parent1 if random.random() < 0.5 else parent2)
        offspring.append(parent2 if random.random() < 0.5 else parent1)
    return offspring


def mutation(offspring):
    mutated_offspring = []
    for individual in offspring:
        if random.random() < mutation_rate:
            mutated_individual = (individual[0] + random.gauss(0, 0.1), individual[1] + random.gauss(0, 0.1), individual[2] + random.gauss(0, 0.1))
        else:
            mutated_individual = individual
        mutated_offspring.append(mutated_individual)
    return mutated_offspring


population = generate_initial_population(population_size)

for generation in range(num_generations):
    fitness_scores = calculate_fitness(population)



    selected_parents = tournament_selection(population, fitness_scores)
    offspring = crossover(selected_parents)
    mutated_offspring = mutation(offspring)

    population = mutated_offspring
    
best_fitness = max(fitness_scores)
best_individual = population[fitness_scores.index(best_fitness)]




print("Best Solution:", best_individual)
print("Best Sensitivity:", best_fitness)


plt.figure()
indices = [1.33, 1.36]
for index in indices:
    Lambda, t = run_simulation(index, best_individual[0], best_individual[1], best_individual[2])
    plt.plot(Lambda, t, label=f"Index = {index}")

plt.xlabel('Wavelength (nm)')

