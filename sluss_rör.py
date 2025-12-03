import random as rm
import numpy as np
import math
from matplotlib import animation
from pylab import *


g=9.82
#HOLESIZE=np.pi*(0.1**2) #här väljer vi storlek på lilla hållet för ALLA slussar
mu = 1e-6  # Dynamic viscosity of water at room temperature (Pa.s)
rho = 1000  # Density of water (kg/m^3)

def colebrook(Re, eps_over_D, t, tol=1e-12, max_iter=100):
    """
    Solves the Colebrook equation for Darcy friction factor f_D.
    Returns f_D.
    """
    if Re <= 10**(-3):
        return 0.0
    elif Re < 2000: #det blev alldrig laminärt
        # Laminar flow
        return 64 / Re
    else:
        # Turbulent flow, use Newton-Raphson to solve Colebrook equation
        #print(t)
        pass
    
    # initial guess for sqrt(f_D)
    x = 0.1  

    for _ in range(max_iter):
        # Colebrook function F(x) = 0
        F = 1/x + 2*math.log10(eps_over_D/3.7 + 2.51/(Re*x))

        # derivative F'(x)
        dF = -1/x**2 + 2 * (
            -2.51/(Re*x**2)
        ) / ( (eps_over_D/3.7) + 2.51/(Re*x) ) / math.log(10)

        # Newton update
        x_new = x - F/dF
        
        if abs(x_new - x) < tol:
            x = x_new
            break
        
        x = x_new

    f_D = x**2
    return f_D


class Sluss:
    def __init__(self,b : float,l:float ,h0 : float,dt : float =0.001, d :float=0.1, L :float=1):
        self.timefound=False
        self.b=b
        self.T=0
        self.l=l
        self.h=h0
        self.A=l*b
        self.dt=dt
        self.u=1
        self.ulist=[1]
        self.connectionup=None
        self.connectiondown=None
        self.hlist=[h0]
        self.Tlist=[0]
        self.settling_time_and_height=[0,0]
        self.d = d
        self.pipe_length = L *0 #för tidigare modell
        self.epsilon = 0.025
        self.K = (0.5+1+1.5) *0 #för tidigare modell

    def add_connectiondown(self, connection ):
            self.connectiondown=connection
            connection.connectionup=self
    def add_connectionup(self, connection):
        self.connectionup=connection
        connection.connectiondown=self
    

    def calculate_flow_out(self):
         #here goes thje function that calculate the flow instantaneously
        if self.h < self.connectiondown.h:
            self.u = -sqrt((2*g*(self.connectiondown.h-self.h))/self.headloss_factor())
        else:
            self.u = sqrt((2*g*(self.h-self.connectiondown.h))/self.headloss_factor())
        self.ulist.append(self.u)
        
    def headloss_factor(self):
        Re= rho * (abs(self.u)*self.d)/ mu #kviskositet för vatten vid rumstemperatur
        eps_over_D= self.epsilon / self.d
        f_D = colebrook(Re, eps_over_D, t=self.T)
        headloss = (1/2)+(f_D/(2))*(self.pipe_length/self.d)+(self.K/(2))#tagit bort g
        return headloss
    
    def update_h(self):
         #V= V +- dt * u * A  + for lower connection, - for upper connection
        self.h=self.h-self.dt*self.u*(np.pi*(self.d/2)**2)/(self.A)
        self.connectiondown.h=self.connectiondown.h+self.dt*self.u*(np.pi*(self.d/2)**2)/(self.connectiondown.A)
        self.hlist.append(self.h)
        if not self.timefound and abs(self.h-self.connectiondown.h)<0.00001:
            self.settling_time_and_height=[self.h,self.T]
            self.timefound=True
        pass
    def run_a_step(self,T):
        self.T=T
        self.calculate_flow_out()
        self.update_h()
        if self.connectiondown.connectiondown==None:
            self.connectiondown.hlist.append(self.connectiondown.h)
        else:
            self.connectiondown.run_a_step(self.T)
        

    def runsim(self,T_max, T_start=0):
        while self.T < T_max:
            if T_start:
                self.T=T_start
                T_start=0
                
            self.calculate_flow_out()
            self.update_h()
            
            self.Tlist.append(self.T)
            self.connectiondown.Tlist.append(self.T)
            
            self.connectiondown.hlist.append(self.connectiondown.h)
            
            self.T=self.T+self.dt

            #self.runsim(T_max)
        pass
    def plot_h(self,title="höjd som funktion av tiden"):
         
        plt.clf()
        plt.title(title)
        plt.plot(self.Tlist,self.hlist)
        plt.plot(self.Tlist, self.connectiondown.hlist)
        #for i in range(len(self.map["x"])-1):
        #    plt.plot([self.map["x"][i], self.map["x"][i+1]], [self.map["y"][i], self.map["y"][i+1]], colorgradient[i])
        plt.xlabel('x')
        plt.ylabel('y')
        #plt.legend()
        plt.savefig(title + ".pdf")
        plt.show()
        
    def plot_flow(self, title="flöde som funktion av tiden"):
        plt.clf()
        plt.title(title)
        plt.plot(self.Tlist[1:],np.array(self.ulist)[1:]*(np.pi*(self.d/2)**2))
        #for i in range(len(self.map["x"])-1):
        #    plt.plot([self.map["x"][i], self.map["x"][i+1]], [self.map["y"][i], self.map["y"][i+1]], colorgradient[i])
        plt.xlabel('x')
        plt.ylabel('y')
        #plt.legend()
        #plt.savefig(title + ".pdf")
        plt.show()

def multi_sluss_plot_h(slusslist: list, T_maxlist: list ,title="multislussplot"):
    plt.clf()
    plt.title(title)
    emptying_time_list=[]
    j=0
    for sluss in slusslist:
        """EJ FUNGERANDE KOD if sluss.connectiondown!=None:
            stop=False
            for i in range(len(sluss.Tlist)-T_maxlist[j]):
                try:
                    if not stop and abs(sluss.hlist[i+T_maxlist[j]]-sluss.connectiondown.hlist[i+T_maxlist[j]]) < 0.1:
                        emptying_time_list.append([sluss.Tlist[i+T_maxlist[j]],sluss.hlist[i+T_maxlist[j]]])
                        stop=True
                except: 
                    pass
        j=j+1"""

        plt.plot(sluss.Tlist, sluss.hlist)
        if sluss.connectiondown!=None:
            plt.plot(sluss.settling_time_and_height[1],sluss.settling_time_and_height[0], "b*")
            print(sluss.settling_time_and_height)
        
    #for i in range(len(self.map["x"])-1):
    #    plt.plot([self.map["x"][i], self.map["x"][i+1]], [self.map["y"][i], self.map["y"][i+1]], colorgradient[i])
    plt.xlabel('x')
    plt.ylabel('y')
    #plt.legend()
    #plt.savefig(title + ".pdf")
    plt.show()

def main():
    slussupper=Sluss(100,100,10)
    slusslower=Sluss(1,1,6)
    slusslowerer=Sluss(1,1,3)
    slusslowerest=Sluss(100,100,0)
    slusslist=[]
    T_maxlist=[]
    
    slussupper.add_connectiondown(slusslower)
    slusslower.add_connectiondown(slusslowerer)
    slusslowerer.add_connectiondown(slusslowerest)
    
    slussupper.runsim(T_max=200)
    print(slussupper.T)
    slusslower.runsim(T_max=400,T_start=slussupper.T)
    slusslowerer.runsim(T_max=600,T_start=slusslower.T)
    slusslist.append(slussupper)
    slusslist.append(slusslower)
    slusslist.append(slusslowerest)
    slusslist.append(slusslowerer)
    T_maxlist.append(0)
    T_maxlist.append(30)
    T_maxlist.append(50)
    T_maxlist.append(90)
    multi_sluss_plot_h(T_maxlist=T_maxlist,slusslist=slusslist)
    
def friction_factor_example():
    Re = 1e5
    eps_over_D = 0.0002
    f_D = colebrook(Re, eps_over_D)
    print(f"Darcy friction factor f_D: {f_D}")

def slussar():
    sluss1=Sluss(10000,10,6, d=1, L=5)
    sluss2=Sluss(35,10,3, d=1, L=5)
    sluss1.add_connectiondown(sluss2)
    sluss1.runsim(T_max=500)
    sluss1.plot_h(title="Slussar med rör")
    #sluss1.plot_flow(title="Flöde genom slussar med rör")
    
if __name__=="__main__":
    #main()
    #print((2*np.log(1/2)*sqrt(3))/np.pi*(self.d/2)**2)
    #friction_factor_example()
    slussar()