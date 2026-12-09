R = 8.314462618 # J / (mol * K)



def convert_to_m3_kg(x):
    # in^3/lb -> cm^3/g, then cm^3/g -> m^3/kg
    return x * (2.54**3) / 453.59237 * 1e-3


class Gas:
    def __init__(self, covolume, molar_mass):
        self.covolume = covolume # m^3 / kg
        self.molar_mass = molar_mass # g / mol

    @property
    def specific_gas_constant(self):
        return R / (self.molar_mass / 1000) # J / (kg * K)


M2 = Gas(covolume=convert_to_m3_kg(27.91), molar_mass=1000)


def noble_abel(V, mg, b, gas_constant, T):
    """ Here p is the pressure of the gas, V is the volume the gas occupies, mg is the mass of
the gas, R is the specific gas constant, T is the absolute temperature, and b is the co-volume
of the gas.

BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (2.27)"""

    return mg * gas_constant * T / (V - mg * b) 




if __name__ == "__main__":
    V = 0.0012 # m^3
    mg = 1 # kg
    T = 3000 # K

    print(noble_abel(V, mg, M2.covolume, M2.specific_gas_constant, T) / 6894.757) # psi