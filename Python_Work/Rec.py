import numpy as np
import pandas as pd
from datetime import date,timedelta
import matplotlib.pyplot as plt
from collections import deque

def create_bills(
            ID,house,Water,T,
            # extra params
            bill_days_mean = 30,
            bill_days_std = 2.5,
            alpha_i_mean = 0,
            alpha_i_std = 10,
            flat_bill_mean = 50,
            flat_bill_std = 10,
            epsilon_std = 1,
            price_mean = 1.2,
            price_std = 0.5,
            loser_factor = 0.6, # -0.5 log points
            winner_factor = 1.04,# 4% increase
            rooms = 3,
        ) -> pd.DataFrame:
        """
        Creates bills for given ID
        """
        info = house.loc[ID]
        start_flat_bills = int(info["start.meter"])
        start_vol_bills = info["start.treatment"]
        bills = []
        bill_days = round(np.random.normal(bill_days_mean,bill_days_std))
        day = start_flat_bills + bill_days
        # TODO : currently the variation in price is random. We want it to be linked to time
        alpha_i = np.random.normal(alpha_i_mean,alpha_i_std)
        while day < T:
            alpha_t = np.log(Water[round(day-bill_days//2)])
            epsilon_it = np.random.normal(0,epsilon_std)
            log_water_fixed = (alpha_t + alpha_i + epsilon_it)
            water_fixed = 0.00133681 * bill_days * np.exp(log_water_fixed)
            price = np.random.normal(price_mean,price_std)
            predicted_bill_vol = water_fixed * price
            fixed_bill = np.random.normal(30,10)
            predicted_bill = predicted_bill_vol + fixed_bill
            flat_bill = np.random.normal(flat_bill_mean,flat_bill_std)
            increment_bill = predicted_bill - flat_bill_mean
            if increment_bill > 5 : water_vol = water_fixed* loser_factor
            elif increment_bill < 5 : water_vol = water_fixed * winner_factor
            else:water_vol = water_fixed # NEUTRAL
            bill_vol = water_vol*price
            if pd.isnull(start_vol_bills): vol = 0
            else: vol = int(day >= start_vol_bills)
            assert not pd.isnull(vol), (start_vol_bills, day)
            total_bill = (bill_vol + fixed_bill) if vol else flat_bill
            monthly_start_date = day - bill_days + 1
            bills.append([ ID, 
                    monthly_start_date, # start.date 
                    np.NaN if vol else monthly_start_date, # start.date.flat
                    rooms, # rooms . TODO : figure out distribution for this
                    water_vol if vol else water_fixed, # water (hundred cubic feet)
                    total_bill, price,
                    bill_days if vol else np.NAN,
                    np.NaN if vol else bill_days, # bill.days.flat
                    np.NaN if vol else 0, # diff.dates
                    bill_vol if vol else np.NaN, # bill.vol
                    fixed_bill if vol else np.NaN, # bill.fix
                    vol ])
            bill_days = round(np.random.normal(bill_days_mean,bill_days_std))
            day += bill_days
        bills = pd.DataFrame(bills,columns=[
            "id","start.date","start.date.flat","rooms","water",
            "total.bill","price","bill.days","bill.days.flat","diff.dates",
            "bill.vol","bill.fix","vol"
        ])
        return bills

def Create_Users(
        T, # number of days for which we have data
        p_f, # fractions of houses in tracking period
        p_v, # fractions of houses in volumetric period
        N = 10000, # total number of houses
        tracking_period = 30*12 # days
    ):
    IDs = np.arange(N,dtype=int)
    np.random.shuffle(IDs) 
    IDs = list(IDs)
    used = 0 # number of IDs used
    Treatments_times = [None]*N # represents at what time house started getting volumetric bills
    Meter_start = [None]*N # start of metering time
    N_f = list((N*np.array(p_f)).round().astype(int))
    N_v = list((N*np.array(p_v)).round().astype(int))
    Track = deque()
    N_v_cur = 0
    for day in range(T):
        inc_N_f = N_f[day] - len(Track)
        inc_N_v = N_v[day] - N_v_cur
        if used >= N : break
        if used + inc_N_f + inc_N_v >= N:break
        if inc_N_f + inc_N_v < 0 : continue 
        # inc_N_f + inc_N_v is the total amount of new meters
        # This being negative isn't possible physically,
        # but might happen due to rounding
        for i in range(inc_N_f+ inc_N_v):
            Track.append(IDs[used])
            Meter_start[IDs[used]] = day
            used += 1
        for i in range(inc_N_v):
            if len(Track) == 0: break
            id = Track[0]
            prob_treat = 1/(1 + np.exp((Meter_start[id] + tracking_period - day)))
            prob_treat = 1 - (1-prob_treat)**len(Track)
            if day > 1 and  (np.random.random() > prob_treat): continue
            id = Track.popleft()
            # We cannot allow tracking period to be too small
            # so, let's treat people probabilistically
            Treatments_times[id] = day
            N_v_cur += 1 

    house = pd.DataFrame(
        {"start.meter":Meter_start, "start.treatment":Treatments_times},
        index=np.arange(N,dtype=int))

    return house

def Seasonal_Water_Consumption(
    t, # array of days
    T_drought, # day of study when drought occured
    Water_peak_pre_drought = 700, # Gallons Per Day
    Water_trough_pre_drought = 300,
    Water_trough_post_drought = 200,
    Water_peak_post_drought = 500,
    ):
    sigmoid = 1/(1 + np.exp(-(t-T_drought)/30)) # using sigmoid to join smoothly
    s = -np.cos(2*np.pi*t/365) # seasonal variation is sinusoidal
    Water_pre_drought = (
        (Water_trough_pre_drought + Water_peak_pre_drought)/2 
        + s*(Water_peak_pre_drought - Water_trough_pre_drought)/2
        )
    Water_post_drought = (
        (Water_trough_post_drought + Water_peak_post_drought)/2
        + s*(Water_peak_post_drought - Water_trough_post_drought)/2)
    Water = Water_pre_drought*(1-sigmoid) + sigmoid*Water_post_drought
    return Water

def Rollout_Distributions(
    start,
    t,T,T_volstart,
    initial_fraction_metered = 2/9,
    final_fraction_volumetric = 5/6,
    tracking_period = 365,
    # first peak around 2011 Jul. This is about 1/9
    first_peak_date = date(2011,7,1),
    first_peak = 1/9,
    first_peak_spread = 365,
    # two other peaks around 2018, merged as a single peak at 2019
    second_peak_date = date(2019,1,1),
    second_peak = 1/9,
    second_peak_spread = 2*365,
    ):
    # initial period
    p_f = (t<T_volstart)*initial_fraction_metered
    fpt = (first_peak_date - start).days
    fp = first_peak*np.exp(-(first_peak_spread**-2)*(t - fpt)**2)
    spt = (second_peak_date - start).days
    sp = second_peak*np.exp(-(second_peak_spread**-2)*(t - spt)**2)
    p_f += sp + fp
    # evolution
    p_v = list(np.zeros_like(t))
    p_v[T_volstart] = p_f[T_volstart-1]
    p_f_delayed = np.concatenate((np.zeros(T_volstart+tracking_period), p_f[T_volstart:][:-tracking_period]))
    p_v = list(p_v)
    # first iteration is just to get the scaling factor
    for day in range(T_volstart+1,T,1):
        val = p_f_delayed[day]
        p_v[day] =  p_v[day-1] + val
    scale_factor = p_v[-1] - p_v[T_volstart]
    # second iteration gives the real data
    for day in range(T_volstart+1,T,1):
        val = p_f_delayed[day]
        p_v[day] =  p_v[day-1] + val*((final_fraction_volumetric - initial_fraction_metered)/scale_factor)
    return p_v,p_f

def Generate():

    end = date(2020,1,1)
    start = date(2008,1,1)
    volstart = date(2010,1,1)
    drought = date(2014,1,1)
    T = (end - start).days
    T_volstart = (volstart - start).days
    T_drought = (drought - start).days
    t = np.arange(T)

    Water = Seasonal_Water_Consumption(t,T_drought)

    p_v,p_f = Rollout_Distributions(start,t,T,T_volstart)

    house = Create_Users(T,p_f,p_v)

    house = house.dropna(subset="start.meter",inplace=False) # remove any houses that aren't metered
    print(house["start.meter"].isnull().mean())
    l = len(house.index)
    chunks = []
    for i,ID in enumerate(house.index):
        bills = create_bills(ID,house,Water,T).round(2)
        chunks.append(bills)
        if i%100 == 0:print(f"{round(100 * (i+1)/l,2)} % done")
    bills = pd.concat(chunks,ignore_index = True)
    return bills

if __name__ == "__main__":
    bills = Generate()
    bills.to_csv("generated_data.csv",index=False)