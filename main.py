import numpy as np
import matplotlib.pyplot as plt
import warnings
import math
import scipy as sc
#warnings.filterwarnings("ignore")

def NewtonsModel(data, gamma):
    global derivatives, df_dx,new
    x1,y1,z1,vx1,vy1,vz1,x2,y2,z2,vx2,vy2,vz2 = data
    r = np.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)

    # for star
    derivatives[0] = vx1
    derivatives[1] = vy1
    derivatives[2] = vz1
    
    derivatives[3] = gamma * (x2 - x1) / r ** 3
    derivatives[4] = gamma * (y2 - y1) / r ** 3
    derivatives[5] = gamma * (z2 - z1) / r ** 3 
    
    return derivatives

def find_dx_db(data, gamma, last):
    global df_dx
    x1,y1,z1,vx1,vy1,vz1,x2,y2,z2,vx2,vy2,vz2 = data
    r = np.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2) 
    #dx/db = dx/dx0 = df/dx * dx/dx0 + df/dx0
    # df/dx = ( dv/dx, dv/dv ) = ( 0,    E)
    #         ( da/dx, da/dv )   (da/dx, 0)
    # df/dx0 = 0
    df_dx[3,0] = gamma* (3.0 * ((x2 - x1) ** 2)/(r ** 5) - r ** (-3)) # dax/dx
    df_dx[3,1] = 3.0 * gamma * (x2 - x1) * (y2 - y1) / (r ** 5) # dax/dy
    df_dx[3,2] = 3.0 * gamma* (x2 - x1) * (z2 - z1) / (r ** 5) # dax/dz
    
    df_dx[4,0] = 3.0 * gamma * (x2 - x1) * (y2 - y1) / (r ** 5) # day/dx
    df_dx[4,1] = gamma * (3.0 * ((y2 - y1) ** 2)/(r ** 5) - r ** (-3)) # day/dy
    df_dx[4,2] = 3.0 * gamma * (z2 - z1) * (y2 - y1) / (r ** 5) # day/dz
    
    df_dx[5,0] = 3.0 * gamma * (x2 - x1) * (z2 - z1) / (r ** 5) # daz/dx
    df_dx[5,1] = 3.0 * gamma * (z2 - z1) * (y2 - y1) / (r ** 5) # daz/dy
    df_dx[5,2] = gamma * (3.0 * ((z2 - z1) ** 2)/(r ** 5) - r ** (-3)) # daz/dz
    return (df_dx @ last)
        
light_year = 9460730472580800 # 1 световой год в метрах
pi =3.1415926535897932384626433832795
declination_BH = -29.00311111 * (pi/180.0) # склонение Черной дыры в радианах
right_ascension_BH = 0.7400546296296296296296 # прямое восхождение Черной дыры(17 часов 45 минут 40.72 с / количество секунд в дне - 86400) 
right_ascension_BH_in_rad = right_ascension_BH * 2.0 * pi - 2.0 * pi# прямое восхождение в радианах(точка отсчета - весеннее равноденствие, направление против часовой стрелки)
# 2пи отнимается для того, чтобы попасть в область значений арктангенса2(-pi; pi)

r_BH_Earth = 25800 * light_year # расстояние от Земли до центра Галактики, где находится Черная дыра StrA* 

r_BH_Earth_x = r_BH_Earth * math.cos(declination_BH) * math.cos(right_ascension_BH_in_rad) / (10 **3)
r_BH_Earth_y = r_BH_Earth * math.cos(declination_BH) * math.sin(right_ascension_BH_in_rad) / (10 ** 3)
r_BH_Earth_z = r_BH_Earth * math.sin(declination_BH) / (10 ** 3)

derivatives = np.array([0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0])
M0 = 1.9891e30  # масса Солнца
M_BH =4.15e6 *  M0  # масса Черной дыры через массу Солнца
M_star = 0  # масса звезды в кг
year = 31536000  # год в секундах

const = 0.124
# данные, на которых не сходилось
#vx = 6602.388310643675  * const* year
vy = 3524.2419056496415 * const * year
vz = 2452.692367181576  * const * year 
x0 = 2282634048.463954
y0 = -12282242745.397459
#z0 = 11491648249.97284



# эталонные данные
#x0 = 2.35287799e+09 
#y0 = -1.21397289e+10  
z0 = 1.14029205e+10  
vx = 2.07903798e+11 * const
#vy = 1.10961344e+11 * const 
#vz = 7.62661153e+10 * const
t0 = 2002.331 # начальное время  
dt =0.001  # шаг по времени
t_final = 2016 # время конца наблюдений

x_BH = 0 # координаты черной дыры в декартовых координатах
y_BH = 0
z_BH = 0  
vx_BH = 0 #скорость Черной дыры по осям xyz в м/с 
vy_BH = 0
vz_BH = 0

Gravity = 6.674301515e-11 * (year ** 2) * (const ** 2) * 10 ** (-9)  # гравитационная постоянная
gamma = Gravity * M_BH
t = np.arange(t0, t_final, dt) # массив отрезков времени 
nt = t.size
t = t.tolist()
t = [round(time,4) for time in t]
nx = 12
function = lambda x : NewtonsModel(x, gamma)
function1 = lambda x,last : find_dx_db(x,gamma ,last)

arcsec = pi / (3600.0 * 180.0) # угловая секунда    
theoretical_data = np.loadtxt("Data.txt")
df_dx = np.zeros((6,6))
df_dx[0,3] = 1.0
df_dx[1,4] = 1.0
df_dx[2,5] = 1.0


def Runge_Kutta_38(x0, dt, nt, f, f1, dx_db):
    # метод Рунге_Кутты 3/8
    x = np.zeros((nx, nt))  # заполняем матрицу с данными нулями
    x[:, 0] = x0
    temp1 = np.empty_like(x[:, 0])
    temp2 = np.empty_like(dx_db[0])
    k11 = np.empty_like(x[:, 0])
    k12 = np.empty_like(dx_db[0])
    k21 = np.empty_like(x[:, 0])
    k22 = np.empty_like(dx_db[0])
    k31 = np.empty_like(x[:, 0])
    k32 = np.empty_like(dx_db[0])
    k41 = np.empty_like(x[:, 0])
    k42 = np.empty_like(dx_db[0])
    for k in range(nt - 1):
        np.dot(dt, f(x[:, k]), out=k11)
        np.dot(f1(x[:, k], dx_db[k]), dt, out=k12)
        # k21 = dt * f(x[:, k] + k11 / 3.0)
        np.divide(k11, 3.0, out=temp1)
        np.add(x[:, k], temp1, out=temp1)
        np.dot(dt, f(temp1), out=k21)
        # k22 = np.dot(f1(x[:, k] + k11 / 3.0, dx_db[k] + k12 / 3.0), dt)
        np.divide(k12, 3.0, out=temp2)
        np.add(dx_db[k], temp2, out=temp2)
        np.dot(f1(temp1, temp2), dt, out=k22)
        # k31 = dt * f(x[:, k] - k11 / 3.0 + k21)
        np.divide(k11, 3.0, out=temp1)
        np.subtract(x[:, k], temp1, out=temp1)
        np.add(temp1, k21, out=temp1)
        np.dot(dt, f(temp1), out=k31)
        # k32 = np.dot(f1(x[:, k] - k11 / 3.0 + k21, dx_db[k] - k12 / 3.0 + k22), dt)
        np.divide(k12, 3.0, out=temp2)
        np.subtract(dx_db[k], temp2, out=temp2)
        np.add(temp2, k22, out=temp2)
        np.dot(f1(temp1, temp2), dt, out=k32)
        # k41 = dt * f(x[:, k] + k11 - k21 + k31)
        np.add(x[:, k], k11, out=temp1)
        np.subtract(temp1, k21, out=temp1)
        np.add(temp1, k31, out=temp1)
        np.dot(dt, f(temp1), out=k41)
        # k42 = np.dot(f1(x[:, k] + k11 - k21 + k31, dx_db[k] + k12 - k22 + k32), dt)
        np.add(dx_db[k], k12, out=temp2)
        np.subtract(temp2, k22, out=temp2)
        np.add(temp2, k32, out=temp2)
        np.dot(dt, f1(temp1, temp2), out=k42)
        # dx = (k11 + 3 * k21 + 3 * k31 + k41) / 8.0
        np.add(k21, k31, out=temp1)
        np.dot(temp1, 3.0, out=temp1)
        np.add(temp1, k11, out=temp1)
        np.add(temp1, k41, out=temp1)
        np.divide(temp1, 8.0, out=temp1)
        # d_dx_db = (k12 + k22 * 3.0 + k32 * 3.0 + k42) * 0.125
        np.add(k22, k32, out=temp2)
        np.dot(temp2, 3.0, out=temp2)
        np.add(temp2, k12, out=temp2)
        np.add(temp2, k42, out=temp2)
        np.divide(temp2, 8.0, out=temp2)
        # Запись новых значений в текущий момент времени в матрицу значений
        
        #x[:, k + 1] = x[:, k] + temp1
        np.add(x[:,k],temp1,out=x[:,k+1])
        np.add(dx_db[k],temp2,out=dx_db[k+1])
    return x, dx_db

# функция для рассчета склонения и прямого восхождения звезды
def find_observed_values(x,y,z):
    #y/x = tan(right_ascension)
    #z / sqrt(x^2 + y^2) = tan(declination)
    return math.atan2((z + r_BH_Earth_z), math.sqrt((x + r_BH_Earth_x) ** 2 + (y + r_BH_Earth_y)**2)) - declination_BH, math.atan2((y + r_BH_Earth_y), (x + r_BH_Earth_x)) - right_ascension_BH_in_rad
    
# функции для построения графика 
def plot(x):
    fig = plt.figure()
    Graph_3D = fig.add_subplot(projection='3d')
    Graph_3D.plot(x[0,:], x[1,:], x[2,:], label='Star S2')
    Graph_3D.plot(x[6,:], x[7,:], x[8,:], label= 'Black hole StrA*', marker='.', markersize=10)
    Graph_3D.plot(x[0,0], x[1,0], x[2,0], label= 'Startpos', marker='.', markersize=10)
    Graph_3D.set_xlabel('X,m')
    Graph_3D.set_ylabel('Y,m')
    Graph_3D.set_zlabel('Z,m')
    Graph_3D.legend()
    plt.show()

def plot_for_observed_values(declination, right_ascension):
    plt.plot(declination,right_ascension, label='right_ascension = function(S2 declination)')
    plt.plot(0,0,label='Black hole', marker='.', markersize=10)
    plt.scatter(theoretical_data[:,2] * arcsec, theoretical_data[:,1] * arcsec,label='model',color='Red')
    plt.legend()
    plt.show()
    
def find_dg_dx(current_data):
    # RIGHT_ASCENSION =  arctg((y + r_BH_Earth_y)/(x + r_BH_Earth_x)) - C
    # DECLINATION = arctg((z+ r_BH_z)/sqrt((x + r_BH_x) **2 + (y + r_BH_y) **2)) - C
    x= (current_data[0] + r_BH_Earth_x)
    y = (current_data[1] + r_BH_Earth_y)
    z = (current_data[2] + r_BH_Earth_z)
    d = x ** 2 + y ** 2
    r = x ** 2 + y ** 2 + z ** 2
    dRA_dx = [0.0] * 6
    dDEC_dx = [0.0] * 6
    dDEC_dx[0] = -1.0 * (z * x) / (r * math.sqrt(d)) #dDEC_dx
    dDEC_dx[1] = -1.0 * (z * y) / (r * math.sqrt(d))#dDEC_dy
    dDEC_dx[2] = np.sqrt(d)/ r  #dDEC_dz
    dRA_dx[0] = -1.0 * y / d #dRA_dx
    dRA_dx[1] = x / d  #dRA_dy
    return np.array([dRA_dx,dDEC_dx])

def find_dr_db(dx_db,x):
    A = np.zeros((66,4))
    for i in range(theoretical_data.shape[0]):
        dg_dx = find_dg_dx(x[i,:6])
        #print(dg_dx)
        # print(np.shape(dg_dx))
        new_matrix = np.zeros((6,4))
        for j in range(6):
            new_matrix[j,0] = dx_db[i][j,0]
            new_matrix[j,1] = dx_db[i][j,1]
            new_matrix[j,2] = dx_db[i][j,4]
            new_matrix[j,3] = dx_db[i][j,5]
            
        dr_db =  -dg_dx @ new_matrix
        A[2*i,:] = dr_db[0,:] # d_deltaRA/db
        A[2*i+1,:] = dr_db[1,:] # d_deltaDEC/db
    return A

def Gauss_Newton(A,sigma,R, current_start):
    first_part = A.T @ np.diag([ sigma ** (-2)] * A.shape[0]) @ A
    second_part =  A.T @ np.diag([sigma ** (-2)] * A.shape[0]) @ R
    L = Cholesky_decomposition(first_part)
    #print(np.linalg.cond(L))
    #L * L.T * x = second_part
    #L * y = second_part
    y = solve_system1(L,second_part)
    #L.T * x = y
    #previous - next = x
    x = np.array([solve_system2(L.T,y)])
    return current_start - x.T

def solve_system1(L, b):
    n = len(L)
    y = np.zeros(len(L))
    y[0] = b[0] / L[0, 0]
    for i in range(1, n):
        s = 0
        for j in range(0, i):
            s += L[i, j] * y[j]
        y[i] = (b[i] - s) / L[i][i]
    return y
 
 
def solve_system2(L, y):
    n = len(L) - 1
    x = np.zeros(len(L))
    x[n] = y[n] / L[n, n]
    for i in range(n - 1, -1, -1):
        s = 0
        for j in range(n, i, -1):
            s += L[i, j] * x[j]
        x[i] = (y[i] - s) / L[i, i]
    return x
    
def correlation(A):
    temp = np.linalg.inv(A.T @ A)
    for i in range (temp.shape[0]):
        for j in range(temp.shape[1]):
            if j !=i:
                temp[i,j] = temp[i,j]/(np.sqrt(temp[i,i]) * np.sqrt(temp[j,j]))
    for i in range(temp.shape[0]):
        temp[i,i] = 1.0 
    return temp
    
    
    
def Cholesky_decomposition(A):
    n = len(A)
    L = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1):
            sum = 0
            if (i == j):
                for k in range(j):
                    sum += L[j][k] ** 2
                L[j][j] = np.sqrt(A[j][j] - sum)
            else:
                for k in range(j):
                    sum += (L[i][k] * L[j][k])
                L[i][j] = (A[i][j] - sum) /L[j][j]
    return L
    
def interpolate_dx_db(data):
    interpolated_dx_db = []
    for i in range(33):
        theoretical_index = int((theoretical_data[i,0] - t[0]) / dt)
        if theoretical_index != 0:
            interpolated_dx_db.append(data[theoretical_index - 1] + (data[theoretical_index] - data[theoretical_index - 1]) * (1.0/(t[theoretical_index] - t[theoretical_index - 1])) * (theoretical_data[i,0] - t[theoretical_index - 1]))
        else: 
            interpolated_dx_db.append(data[0])
    return interpolated_dx_db

def interpolate_x(x):
    # интерполяция методом Ньютона на неравномерную сетку координат и скоростей звезды
    interpolated_x = np.zeros((theoretical_data.shape[0],12))
    for i in range(theoretical_data.shape[0]):
        theoretical_index = int((theoretical_data[i,0] - t[0]) / dt)
        if theoretical_index != 0:
            interpolated_x[i,:] = x[:,theoretical_index - 1] + (x[:,theoretical_index] - x[:,theoretical_index - 1]) *  (1.0 / (t[theoretical_index] - t[theoretical_index - 1])) * (theoretical_data[i,0] - t[theoretical_index - 1])
        else:
            interpolated_x[0,:] = x[:,0]
    return interpolated_x    
    
def inverse_problem():
    accuracy = 0.000015 * arcsec
    right_ascension_star,declination_star =[], []
    R = [0] * (theoretical_data.shape[0] * 2)
    sigma = 0.001  * arcsec # стандартное отклонениe
    dx_db =[]
    data0 = np.array([x0, y0, z0, vx,vy,vz,x_BH,y_BH,z_BH,vx_BH,vy_BH,vz_BH]) # матрица, заполненная начальными данными
    iteration = 1
    while(1):
        right_ascension_star.clear()
        declination_star.clear()
        R = [0] * (theoretical_data.shape[0] * 2)
        dx_db.clear()
        dx_db.append(np.zeros((6,6)))
        for i in range(6):
            dx_db[0][i,i] = 1.0
        for i in range(nt - 1):
            dx_db.append(np.zeros((6,6)))
        x,dx_db = Runge_Kutta_38(data0, dt / const, nt,function,function1,dx_db)
        plot(x)
        new_x = interpolate_x(x)
        new_dx_db = interpolate_dx_db(dx_db)    
        for i in range(theoretical_data.shape[0]):
            DEC, RA = find_observed_values(new_x[i,0], new_x[i,1], new_x[i,2])
            R[2 * i] = theoretical_data[i,1] * arcsec- RA
            R[2 * i + 1] = theoretical_data[i,2] * arcsec - DEC# вычисление ошибок delta r
        print("На ",iteration, "-м шаге начальные данные выглядят так:", sep='')
        print(data0[:6])
        print("Средняя ошибка на данном шаге составляет: ")
        print(np.mean(R) / arcsec, end='\n\n')
        if abs(np.mean(R)) <= accuracy: 
            print("Финальные начальные данные выглядят следующим образом:") 
            print(data0[:6]) 
            plot(x) 
            break 
        A = find_dr_db(new_dx_db, new_x) # нахождение матрицы А 
        prev_data = []
        prev_data.append(data0[0])
        prev_data.append(data0[1])
        prev_data.append(data0[4])
        prev_data.append(data0[5])
        new_start = Gauss_Newton(A,sigma,np.array([R]).T,np.array([prev_data]).T) 
        data0[0] = new_start[0]
        data0[1] = new_start[1]  
        data0[4] = new_start[2]
        data0[5] = new_start[3]
         
        iteration +=1 
        # vx z0  3 4
         
inverse_problem()