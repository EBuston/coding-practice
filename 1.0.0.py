import numpy as np
import matplotlib.pyplot as plt
from tabulate import tabulate
from scipy.linalg import ishermitian
import scipy.constants as const
global h_bar, m_e, e
h_bar = 1.054572*10**(-34) # in J s
#h_bar = 6.582119569 * 10**(-16) #eV s
#m_e = 9.109384*10**(-31)
m_e = const.m_e
e = const.e
#e = 1.6*10**(-19)
A_si = 5.43*10**(-10)

def find_gs(min, max, total_vectors):
    g = np.zeros((total_vectors, 3)) #=> 2d matrix, 125x3
    n_2 = np.zeros(total_vectors)
    h=0
    for i in range(min,max,1): # loops through all options of $n_x$
        for j in range (min,max,1): # loops through $n_y$
            for k in range (min,max,1): # loops through $n_z$
                g[h,0] = -i+j+k
                g[h,1] = i-j+k
                g[h,2] = i+j-k

                n_2[h]= g[h,0]**2 + g[h,1]**2 + g[h,2]**2

                h+=1
    return np.array(g), np.array(n_2)

def find_unique(g, n_2, num_lowest_n_2s):
    unique=[] #the list of unique n_2 values
    for m in n_2:
        if m not in unique:
            unique.append(float(m))
    list.sort(unique)
    first = [] # first vectors with (num_lowest_n_2s) lowest magnitude values
    
    for h in range(num_lowest_n_2s):
        for q in range(len(n_2)):
            if float(n_2[q]) == unique[h]:
                first.append(g[q]) 
    #print(unique[0:num_lowest_n_2s])
    return np.array(first)

def V_g_dd_fcc(g_dd, g_dd_mag, V_of_mag_g_d):
    #function to set up the V_g'' = V_(g-g') terms in the NxN matrix employing N lowest magnitude RLVs 
    #this only works for fcc lattices like Si, not GaAr, for which another function must be used
    # currently doesn't take into account filtering out g'' with certain magnitudes

    S_of_g_dd, sum_of_n_d_sq, V_g_dd = [], [], []
    for i in range(len(g_dd)):
        V_row = []
        S_of_g_dd_row = []
        for j in range(len(g_dd)):
            s = abs(g_dd[i][j][0])**2 + abs(g_dd[i][j][1])**2 + abs(g_dd[i][j][2])**2
            #if g_dd_mag[i][j] in considered_form_factors:
            sum_of_n_d_sq.append(g_dd_mag[i][j])

            S_of_g_dd_row.append(np.cos(np.pi/4 * (g_dd[i][j][0] + g_dd[i][j][1] + g_dd[i][j][2])))
            for k in V_of_mag_g_d:
                if s==k[0]:
                    V = k[1]
                else:
                    V = 0
            V_row.append(V)
        S_of_g_dd.append(S_of_g_dd_row)
        V_g_dd.append(V_row)
    return np.array(S_of_g_dd)*np.array(V_g_dd) #, np.array(sum_of_n_d_sq) #multiplies matricies element-wise

#create matrix of g_dd s
def matrix_g_dd(gs):
    g_dd = []
    g_dd_mag = []
    for i in range(len(gs)):
        row = []
        row_mag_sq = []
        for j in range(len(gs)):
            val = gs[i] - gs[j]
            row_mag_sq.append(val[0]**2 + val[1]**2 + val[2]**2)
            row.append(val)
        g_dd.append(row)
        g_dd_mag.append(row_mag_sq)
    return np.array(g_dd), np.array(g_dd_mag)

V_of_mag_free = [[3,0],[8,0],[11,0]] #for free electron
V_of_mag_ff = [[3,-3.04768],[8,0.74831],[11,0.97961]] # in units of eV
considered_form_factors_Si = [3,8,11] #considered form factors V3, V8, V11
#different values of k
k_lambda = np.array([0,0,0])#*2*np.pi/A_si
k_L = np.array([0.5, 0.5, 0.5])#*2*np.pi/A_si #trial setting for vector k
k_X = np.array([1,0,0])#*2*np.pi/A_si
k_K = np.array([0.75,0.75,0])#*2*np.pi/A_si

'''g, n_2 = find_gs(-2,3,125)
first_vectors = find_unique(g,n_2,3)'''


def energy_matrix(gs, k,use_g):
    M = []
    if use_g:
        for i in range(len(gs)):
            M_row = []
            for j in range(len(gs)):
                if i==j:
                    vector_mag_sq = ((k[0]+gs[i][0])**2 + (k[1]+gs[i][1])**2 + (k[2]+gs[i][2])**2) * ((2*np.pi/A_si)**2)
                    element = ((h_bar**2)/(2*m_e*e)) * vector_mag_sq
                else:
                    element = 0
                M_row.append(element)
            M.append(M_row)
    else:
        for i in range(len(gs)):
            M_row = []
            for j in range(len(gs)):
                if i==j:
                    vector_mag_sq = ((k[0]+gs[0])**2 + (k[1]+gs[1])**2 + (k[2]+gs[2])**2) * ((2*np.pi/A_si)**2)
                    element = ((h_bar**2)/(2*m_e*e)) * vector_mag_sq
                else:
                    element = 0
                M_row.append(element)
            M.append(M_row)
    return np.array(M)

def energy_e_vals(M):
    return np.linalg.eigvalsh(M)

def vals_for_a_k(k,A,V_of_mag,use_g):
    if use_g:
        g, n_2 = find_gs(-2,3,125)
        first_vectors = find_unique(g,n_2,3)
        g_dd, g_dd_mag = matrix_g_dd(first_vectors)
        V_g_dd_vals = V_g_dd_fcc(g_dd,g_dd_mag, V_of_mag)
        M = energy_matrix(first_vectors,k,use_g)
    else:
        gs = [0,0,0]
        M = energy_matrix(gs,k,use_g)
    return energy_e_vals(M)
#print(vals_for_a_k(k_L,A_si))


def e_vals_between_ks(k1,k2,A,num_pts, V_of_mag,use_g):
    #ks = np.linspace(0,2*np.pi/A,200)
    ks = np.linspace(0,1,num_pts)
    #print(ks)
    energies = []
    for i in ks:
        k_vector = k2 * i
        #print(k_vector)
        energies_for_k_vector = vals_for_a_k(k_vector,A,V_of_mag,use_g)
        #print(energies_for_k_vector)
        energies.append(energies_for_k_vector)
    #print(energies)
    return ks, energies

def predicted_free_electron_model(k1,k2,num_pts):
    ks = np.linspace(0,1,num_pts)
    energies = []
    for i in ks:
        k_vector = k2 * i
        energy_for_k = ((h_bar**2) / (2*m_e*e))* ((k_vector[0])**2 + (k_vector[1])**2 + (k_vector[2])**2) * ((2*np.pi/A_si)**2)
        energies.append(energy_for_k)
    return ks,energies

k_vals = [k_L,k_lambda,k_X, k_K]

def display_free_electron_band_structure_energies():
    plt.figure(figsize=(5,4))
    #plt.title('Free electron model')
    plt.xlabel('k') # axis labels and units
    plt.ylabel('Energy (eV)')

    lam_to_L_x, lam_to_L_y = e_vals_between_ks(k_lambda,k_L,A_si,400,V_of_mag_free,True)
    lam_to_L_x_predicted, lam_to_L_y_predicted = predicted_free_electron_model(k_lambda,k_L,400)

    lam_to_X_x, lam_to_X_y = e_vals_between_ks(k_lambda,k_X, A_si,300,V_of_mag_free,True)
    lam_to_X_x_predicted, lam_to_X_y_predicted = predicted_free_electron_model(k_lambda,k_X,300)
    plt.scatter([lam_to_L_x_predicted[0]*0.75],lam_to_L_y_predicted[len(lam_to_L_x_predicted)-1],s=20,color='lightsteelblue',marker='x',label='Predicted free electron model')
    plt.scatter([lam_to_L_x[0]*0.75]*15, lam_to_L_y[len(lam_to_L_x)-1],s=2,color='darkmagenta',marker='x',label='Calculated free electron model')

    for i in range(len(lam_to_L_x)):
        plt.scatter([lam_to_L_x_predicted[i]*0.75], lam_to_L_y_predicted[len(lam_to_L_x_predicted)-i-1],s=20,color='lightsteelblue',alpha=.3,marker='x')
        plt.scatter([lam_to_L_x[i]*0.75]*15, lam_to_L_y[len(lam_to_L_x)-i-1],s=2,color='darkmagenta',marker='x')
        #plt.show()
    indent = lam_to_L_x[-1]*0.75
    for i in range(len(lam_to_X_x)):
        plt.scatter([lam_to_X_x_predicted[i] + indent], lam_to_X_y_predicted[i],s=20,color='lightsteelblue',alpha=.3,marker='x')
        plt.scatter([lam_to_X_x[i] +indent]*15, lam_to_X_y[i],s=2,color='darkmagenta',marker='x')

    plt.xticks([0,indent,lam_to_X_x[-1]+indent],['L','\u0393','X'])
    plt.legend()
    #plt.axline()
    plt.show()

def table_of_results_free_electron(k_L,k_lambda,k_X,k_K,A_si):
    a = [
        ['k_L', vals_for_a_k(k_L,A_si,V_of_mag_free,True)],
        ['k_lambda', vals_for_a_k(k_lambda,A_si,V_of_mag_free,True)],
        ['k_X', vals_for_a_k(k_X,A_si,V_of_mag_free,True)],
        ['k_K', vals_for_a_k(k_K,A_si,V_of_mag_free,True)] 
    ]

    # create header
    headers = ["Vector", "Energy Eigenvalues"]

    print(tabulate(a, headers=headers, tablefmt="grid"))

#table_of_results_free_electron(k_L,k_lambda,k_X,k_K,A_si)
display_free_electron_band_structure_energies()


def display_band_structure_energies():
    plt.figure(figsize=(5,4))
    plt.title('model')
    plt.xlabel('k') # axis labels and units
    plt.ylabel('Energy (eV)')

    lam_to_L_x, lam_to_L_y = e_vals_between_ks(k_lambda,k_L,A_si,400,V_of_mag_ff)

    lam_to_X_x, lam_to_X_y = e_vals_between_ks(k_lambda,k_X, A_si,300,V_of_mag_ff)

    for i in range(len(lam_to_L_x)):
        plt.scatter([lam_to_L_x[i]*0.75]*15, lam_to_L_y[len(lam_to_L_x)-i-1],s=0.2,color='darkmagenta')
        #plt.show()
    indent = lam_to_L_x[-1]*0.75
    for i in range(len(lam_to_X_x)):
        plt.scatter([lam_to_X_x[i] +indent]*15, lam_to_X_y[i],s=0.2,color='darkmagenta')

    plt.xticks([0,indent,lam_to_X_x[-1]+indent],['L','\u0393','X'])
    #plt.axline()
    plt.show()

#display_band_structure_energies()